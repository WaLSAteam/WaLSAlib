# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Conservative tracklets followed by offline one-to-one global gap closing.

No merge/split edges exist. Contested single detections are excluded from
identity assignment. Uniqueness margins and forward/backward prediction are
heuristics, not posterior probabilities. Gaps never acquire invented masks.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from .validation import timestamps, detection_table

@dataclass(frozen=True)
class LinkConfig:
    """Motion, uniqueness and gap-closing criteria for a single diagnostic.

    max_step is the allowed displacement in pixels per median sampling
    interval, or per frame without exposure times. prediction_gate limits
    endpoint prediction error in pixels. max_gap counts missing frames and
    max_gap_seconds optionally limits elapsed time between endpoints."""
    max_step: float = 8.0
    margin: float = 0.8
    max_gap: int = 3
    prediction_gate: float = 3.0
    appearance_weight: float = 1.0
    gap_penalty: float = 0.4
    max_gap_seconds: float | None = None


def assign(cost,gate,margin):
    """Find one-to-one links below the cost gate.

    Apply the uniqueness margin from both ends of each proposed link.
    Dummy columns let a track remain unassigned if eligible links are absent."""
    if cost.size==0:return []
    allowed=np.isfinite(cost)&(cost<gate)
    for matrix,mask in ((cost,allowed),(cost.T,allowed.T)):
        for i in range(len(matrix)):
            vals=np.sort(matrix[i][np.isfinite(matrix[i])&(matrix[i]<gate)])
            if len(vals)>1 and vals[1]-vals[0]<margin:mask[i]=False
    padded=np.full((len(cost),cost.shape[1]+len(cost)),gate)
    padded[:,:cost.shape[1]]=np.where(allowed,cost,1e9)
    ii,jj=linear_sum_assignment(padded)
    return [(i,j) for i,j in zip(ii,jj) if j<cost.shape[1] and allowed[i,j]]


def _endpoint_assignment(cost, gate, margin):
    """Solve each disconnected bipartite graph with the same assignment rule.

    Start and end vertices are distinct even for the same tracklet. Separate
    components share neither real edges nor constraints on dummy assignments.
    """
    left, right = {}, {}
    for (i, j), value in cost.items():
        if value < gate:
            left.setdefault(i, []).append(j)
            right.setdefault(j, []).append(i)
    pairs, seen = [], set()
    for root in sorted(left):
        if root in seen:
            continue
        rows, cols, stack = set(), set(), [root]
        while stack:
            i = stack.pop()
            if i in rows:
                continue
            rows.add(i)
            for j in left[i]:
                if j not in cols:
                    cols.add(j)
                    stack.extend(right[j])
        seen.update(rows)
        rows, cols = sorted(rows), sorted(cols)
        block = np.array([[cost.get((i, j), np.inf) for j in cols] for i in rows])
        pairs.extend((rows[a], cols[b]) for a, b in assign(block, gate, margin))
    return sorted(pairs)


def velocity(rows,at_end=True):
    """Fit a local (vx, vy) from up to three endpoint samples.

    The internal clock counts median sampling intervals. A single measurement
    has zero predicted drift for the first association step."""
    r=rows[-3:] if at_end else rows[:3]
    if len(r)<2:return np.zeros(2)
    t=np.array([x.get('_link_time',x['frame']) for x in r],float)
    xy=np.array([[x['x_px'],x['y_px']] for x in r])
    return np.linalg.lstsq(np.c_[t-t.mean(),np.ones(len(t))],xy,rcond=None)[0][0]


def link_sequence(detections,config=LinkConfig(),times_s=None):
    """Return assigned measurements, offline links and ambiguity events.

    Stage 1: strict consecutive-frame tracklets, with prediction and appearance.
    Stage 2: one global endpoint LAP over all tracklets, allowing short gaps
    only when both endpoint velocities and appearance support a unique link.
    Forward-time constraints prevent cycles and simultaneous identities merging.
    """
    c=config
    detection_table(detections)
    count=int(detections.frame.max())+1 if len(detections) else (len(times_s) if times_s is not None else 0)
    if times_s is not None:count=max(count,len(times_s))
    times=timestamps(times_s,count)
    cadence=float(np.median(np.diff(times))) if len(times)>1 else 1.
    clock=(times-times[0])/cadence if len(times) else times
    if not np.isfinite((c.max_step,c.margin,c.prediction_gate,c.appearance_weight,c.gap_penalty)).all():
        raise ValueError('Temporal costs and gates must be finite.')
    if not isinstance(c.max_gap,(int,np.integer)) or c.appearance_weight<0 or c.gap_penalty<0:
        raise ValueError('max_gap must be integer; weights must be non-negative.')
    if c.max_gap_seconds is not None and (times_s is None or not np.isfinite(c.max_gap_seconds) or c.max_gap_seconds<=0):
        raise ValueError('max_gap_seconds needs physical timestamps and a positive finite duration.')
    if c.max_step<=0 or c.margin<0 or c.max_gap<0 or c.prediction_gate<=0:
        raise ValueError('Invalid temporal gates.')
    rows=detections.to_dict('records');by_frame={}
    for r in rows:r['_link_time']=float(clock[int(r['frame'])])
    for r in rows:
        if r['usable']:by_frame.setdefault(int(r['frame']),[]).append(r)
    tracks=[];active=[];events=[];blocked=set();quarantine=[]
    for row in rows:
        if row.get('temporal_status') == 'ambiguous':
            blocked.add(row['detection_id'])
            events.append(dict(frame=row['frame'], detection_id=row['detection_id'],
                               reason='ambiguous temporal blend'))
    for t in range(count):
        elapsed=float(clock[t]-clock[t-1]) if t else 1.
        step_gate=c.max_step*elapsed
        current=by_frame.get(t,[])
        previous=[tracks[k][-1] for k in active]
        dist=cdist([[r['x_px'],r['y_px']] for r in previous],[[r['x_px'],r['y_px']] for r in current]) if previous and current else np.empty((len(previous),len(current)))
        # Keep unresolved encounters unassigned until multiple peaks return.
        retained=[]
        locations = np.array([(r["x_px"], r["y_px"]) for r in current]).reshape(-1, 2)
        for centre,expiry,expected in quarantine:
            if t>expiry:continue
            near=[current[j] for j in np.flatnonzero(np.hypot(*(locations-centre).T) < 1.5*c.max_step)]
            if len(near)<expected:
                for r in near:
                    blocked.add(r['detection_id']);events.append(dict(frame=t,detection_id=r['detection_id'],reason='unresolved encounter persists'))
                if near:centre=np.mean([[r['x_px'],r['y_px']] for r in near],axis=0)
                retained.append((centre,expiry,expected))
        quarantine=retained
        # Connected candidate subnetworks with fewer observations than histories.
        adjacency=dist<step_gate
        visited=set()
        for i in range(len(previous)):
            if i in visited:continue
            old={i};new=set();changed=True
            while changed:
                before=(len(old),len(new))
                new.update(j for k in old for j in np.flatnonzero(adjacency[k]))
                old.update(k for j in new for k in np.flatnonzero(adjacency[:,j]))
                changed=before!=(len(old),len(new))
            visited.update(old)
            if new and len(old)>len(new):
                centre=np.mean([[current[j]['x_px'],current[j]['y_px']] for j in new],axis=0)
                quarantine.append((centre,t+c.max_gap+2,len(old)))
                for j in new:
                    r=current[j];blocked.add(r['detection_id'])
                    events.append(dict(frame=t,detection_id=r['detection_id'],reason='fewer resolved peaks than incoming histories'))
        # If two distinct histories approach one broadened observation, neither inherits it.
        for j,r in enumerate(current):
            nearby=np.flatnonzero(dist[:,j]<step_gate)
            if len(nearby)>=2:
                close=cdist([[previous[i]['x_px'],previous[i]['y_px']] for i in nearby],[[r['x_px'],r['y_px']]])[:,0]
                if np.sort(close)[1]-np.sort(close)[0]<c.margin or r['area_px2']>1.3*np.median([previous[i]['area_px2'] for i in nearby]):
                    blocked.add(r['detection_id']);events.append(dict(frame=t,detection_id=r['detection_id'],reason='contested or unresolved blend'))
                    # Preserve the encounter after a competing history drops out.
                    # Otherwise the survivor can inherit the same blend one frame later.
                    quarantine.append((np.array([r['x_px'],r['y_px']]),t+c.max_gap+2,len(nearby)))
        cost=np.full(dist.shape,np.inf)
        for i,k in enumerate(active):
            pred=np.array([previous[i]['x_px'],previous[i]['y_px']])+velocity(tracks[k])*elapsed
            for j in np.flatnonzero(dist[i] <= step_gate):
                r = current[j]
                if r['detection_id'] in blocked:continue
                p=np.array([r['x_px'],r['y_px']])
                appearance=abs(np.log(r['residual_peak']/previous[i]['residual_peak']))
                cost[i,j]=np.linalg.norm(p-pred)+c.appearance_weight*appearance
        links=assign(cost,step_gate,c.margin)
        new_active=[];used=set()
        for i,j in links:
            k=active[i];tracks[k].append(current[j]);new_active.append(k);used.add(j)
        for j,r in enumerate(current):
            if j not in used and r['detection_id'] not in blocked:
                new_active.append(len(tracks));tracks.append([r])
        active=new_active
    # Entire-sequence endpoint association. Interior masks remain unchanged.
    # Full fields contain many thousands of short tracklets. Index eligible
    # starts by time and position instead of allocating an N x N cost matrix.
    starts = {}
    for j, track in enumerate(tracks):
        if len(track) >= 2:
            starts.setdefault(track[0]['frame'], []).append(j)
    trees = {t: cKDTree([(tracks[j][0]['x_px'], tracks[j][0]['y_px']) for j in ids])
             for t, ids in starts.items()}
    cost, details, initial_velocity = {}, {}, {}
    for i, track in enumerate(tracks):
        if len(track) < 2:
            continue
        end = track[-1]
        va = velocity(track)
        position = np.array([end['x_px'], end['y_px']])
        for t in range(int(end['frame']) + 1, min(count, int(end['frame']) + c.max_gap + 2)):
            if t not in starts:
                continue
            if c.max_gap_seconds is not None and times[t]-times[int(end['frame'])] > c.max_gap_seconds:
                continue
            dt = t - end['frame']
            duration = clock[t] - end['_link_time']
            radius = c.max_step * duration
            for index in trees[t].query_ball_point(position, np.nextafter(radius, np.inf)):
                j = starts[t][index]
                start = tracks[j][0]
                delta = np.array([start['x_px'], start['y_px']]) - position
                forward = np.linalg.norm(delta-va*duration)
                if forward > c.prediction_gate or np.linalg.norm(delta) > radius:
                    continue
                if j not in initial_velocity:
                    initial_velocity[j] = velocity(tracks[j], False)
                backward = np.linalg.norm(delta-initial_velocity[j]*duration)
                if backward > c.prediction_gate:
                    continue
                app = abs(np.log(start['residual_peak']/end['residual_peak']))
                cost[i,j] = (forward+backward)/2+c.appearance_weight*app+c.gap_penalty*(dt-1)
                details[i,j] = (dt-1, forward, backward)
    pairs = _endpoint_assignment(cost, c.prediction_gate+c.gap_penalty*c.max_gap, c.margin)
    events_by_frame = {}
    for event in events:
        events_by_frame.setdefault(event['frame'], []).append(event)
    # Keep a separate chain for tentative links across unresolved encounters.
    # Only the accepted predecessor chain contributes to persistent track_id.
    predecessor={};hypothesis_predecessor={j:i for i,j in pairs};edges=[]
    lookup={r['detection_id']:r for r in rows}
    for i,j in pairs:
        gap,forward,backward=details[i,j]
        end=tracks[i][-1];start=tracks[j][0];v=velocity(tracks[i])
        uncertain=False
        for t in range(end['frame']+1, start['frame']):
            for event in events_by_frame.get(t, ()):
                observed=lookup[event['detection_id']]
                predicted=np.array([end['x_px'],end['y_px']])+v*(clock[int(event['frame'])]-end['_link_time'])
                if np.linalg.norm(predicted-np.array([observed['x_px'],observed['y_px']]))<1.5*c.max_step:
                    uncertain=True;break
        if not uncertain:predecessor[j]=i
        edges.append(dict(from_tracklet=i,to_tracklet=j,missing_frames=gap,cost=float(cost[i,j]),
                          forward_error=forward,backward_error=backward,identity_accepted=not uncertain,
                          status='tentative unresolved bridge' if uncertain else 'accepted gap link'))
    assigned=[]
    for k,track in enumerate(tracks):
        root=k
        while root in predecessor:root=predecessor[root]
        hypothesis=k
        while hypothesis in hypothesis_predecessor:hypothesis=hypothesis_predecessor[hypothesis]
        for row in track:assigned.append(dict(row,track_id=root,tracklet_id=k,hypothesis_id=hypothesis))
    output=pd.DataFrame(assigned,columns=list(detections.columns)+['track_id','tracklet_id','hypothesis_id'])
    if len(output):output=output.sort_values(['track_id','frame']).reset_index(drop=True)
    assert not output.duplicated(['track_id','frame']).any()
    assert not output.detection_id.duplicated().any()
    return output,pd.DataFrame(edges,columns=['from_tracklet','to_tracklet','missing_frames','cost','forward_error','backward_error','identity_accepted','status']),pd.DataFrame(events,columns=['frame','detection_id','reason'])
