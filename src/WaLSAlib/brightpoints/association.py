# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Reference-constrained, whole-sequence counterpart selection.

Cross-diagnostic gates reject associations; they never change a measured mask,
filter, threshold or centroid. Areas may increase or decrease. Costs and their
margins are heuristic, not posterior probabilities or magnetic connectivity.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd

@dataclass(frozen=True)
class AssociationConfig:
    """Position, size and continuity limits for paired, co-registered diagnostics.

    max_offset_px bounds the separation between intensity centres. The
    permitted area ratio ranges from 1 / max_area_ratio to max_area_ratio.
    large_height_separation doubles both limits. ambiguity_margin measures
    a difference in path cost. It has no probability interpretation."""
    max_offset_px: float = 8.0
    max_area_ratio: float = 4.0
    large_height_separation: bool = False
    max_step_px: float = 10.0
    ambiguity_margin: float = 0.3
    missing_cost: float = 3.0
    allow_elongated_review: bool = True
    maximum_review_aspect: float = 3.5


def select_counterpart(detections,anchor,reference_frame,seed_xy,config=AssociationConfig(),unresolved_events=None):
    """Return selected observations, frame decisions and all candidate gate results.

    Anchor is an independently measured continuum track with frame/x_px/y_px/
    area_px2 columns. Missing anchor frames receive no counterpart. A Viterbi
    path must pass through the inspected reference seed. Forward/backward
    min-marginal differences flag competing complete paths. No masks or missing
    measurements are filled. Pass linker events to keep unresolved blends
    excluded even if their cross-diagnostic position and size look plausible.
    Relaxed-height mode doubles the two explicit gates;
    it does not infer a formation height or require monotonic expansion.
    """
    c=config
    if 'frame' not in anchor or anchor.frame.duplicated().any():
        raise ValueError('Anchor needs one unique measured row per frame.')
    if not np.isfinite(anchor[['frame','x_px','y_px','area_px2']].to_numpy(dtype=float)).all() or (anchor.area_px2<=0).any():
        raise ValueError('Anchor positions and positive areas must be finite.')
    if not np.isfinite(seed_xy).all() or len(seed_xy)!=2:
        raise ValueError('seed_xy must be a finite (x,y) pair.')
    if len(anchor)==0:raise ValueError('A measured anchor track is required.')
    if c.max_offset_px<=0 or c.max_area_ratio<1 or c.max_step_px<=0 or c.ambiguity_margin<0 or c.missing_cost<=0:
        raise ValueError('Invalid association gates.')
    offset_limit=c.max_offset_px*(2 if c.large_height_separation else 1)
    ratio_limit=c.max_area_ratio*(2 if c.large_height_separation else 1)
    anchor=anchor.set_index('frame') if 'frame' in anchor.columns else anchor.copy()
    count=int(max(detections.frame.max() if len(detections) else 0,anchor.index.max()))+1
    audit=detections.copy();audit['association_reason']='anchor unavailable'
    audit['association_offset_px']=np.nan;audit['association_area_ratio']=np.nan
    audit['shape_caution']=False
    blocked=set() if unresolved_events is None else set(unresolved_events.detection_id)
    states=[];emissions=[]
    for t in range(count):
        rows=[]
        if t in anchor.index:
            a=anchor.loc[t]
            for i,r in audit[audit.frame==t].iterrows():
                delta=float(np.hypot(r.x_px-a.x_px,r.y_px-a.y_px))
                ratio=float(r.area_px2/a.area_px2)
                reason='eligible'
                caution=bool(c.allow_elongated_review and not r.edge and not r.ridge and not r.get('invalid_contact',False) and
                             3.0<r.aspect_ratio<=c.maximum_review_aspect and r.scale_px<=6.0)
                if r.detection_id in blocked:reason='unresolved temporal encounter'
                elif not r.usable and not caution:reason='intrinsic shape/edge rejection'
                elif delta>offset_limit:reason='cross-diagnostic offset'
                elif not 1/ratio_limit<=ratio<=ratio_limit:reason='cross-diagnostic area ratio'
                audit.loc[i,['association_reason','association_offset_px','association_area_ratio']]=[reason,delta,ratio]
                audit.loc[i,'shape_caution']=caution
                if reason=='eligible':rows.append(audit.loc[i].to_dict())
        # The missing state competes with the measured candidates at every exposure.
        # This allows a gap even when a bright neighbour lies inside both gates.
        states.append([None]+rows)
        emissions.append(np.array([c.missing_cost]+[r['association_offset_px']/offset_limit+.15*abs(np.log(r['association_area_ratio']))+(.5 if r['shape_caution'] else 0.) for r in rows]))
    if not 0<=reference_frame<count:raise ValueError('Reference outside the observations.')
    candidates=states[reference_frame]
    distances=[np.hypot(r['x_px']-seed_xy[0],r['y_px']-seed_xy[1]) if r is not None else np.inf for r in candidates]
    chosen=int(np.argmin(distances))
    if distances[chosen]>6:raise ValueError('No eligible reference counterpart; inspect gates and seed.')
    emissions[reference_frame][:]=np.inf;emissions[reference_frame][chosen]=0.

    def transitions(t):
        matrix=np.full((len(states[t-1]),len(states[t])),np.inf)
        for i,p in enumerate(states[t-1]):
            for j,r in enumerate(states[t]):
                if p is None or r is None:
                    matrix[i,j]=0. if p is None and r is None else .5
                    continue
                distance=np.hypot(r['x_px']-p['x_px'],r['y_px']-p['y_px'])
                if distance>c.max_step_px:continue
                pa=anchor.loc[t-1];ra=anchor.loc[t]
                drift=np.hypot((r['x_px']-ra.x_px)-(p['x_px']-pa.x_px),
                               (r['y_px']-ra.y_px)-(p['y_px']-pa.y_px))
                matrix[i,j]=.5*drift/c.max_step_px+.1*abs(np.log(r['area_px2']/p['area_px2']))
        return matrix

    # Forward costs select the minimum-cost path through the reference seed.
    # Adding backward costs gives the best complete path through each alternative
    # at a given frame, so the ambiguity margin includes evidence on both sides.
    forward=[emissions[0].copy()];backpointers=[None];edges=[None]
    for t in range(1,count):
        edge=transitions(t);edges.append(edge)
        score=forward[-1][:,None]+edge
        backpointers.append(score.argmin(axis=0));forward.append(emissions[t]+score.min(axis=0))
    backward=[np.zeros(len(s)) for s in states]
    for t in range(count-2,-1,-1):backward[t]=(edges[t+1]+emissions[t+1][None,:]+backward[t+1][None,:]).min(axis=1)
    path=[int(forward[-1].argmin())]
    for t in range(count-1,0,-1):path.append(int(backpointers[t][path[-1]]))
    path=path[::-1];selected=[];decisions=[]
    for t,j in enumerate(path):
        r=states[t][j];total=forward[t]+backward[t]
        alternatives=np.delete(total,j);margin=float(alternatives.min()-total[j]) if len(alternatives) else np.inf
        accepted=r is not None and (t==reference_frame or margin>=c.ambiguity_margin)
        if t==reference_frame:margin=np.nan  # Manual constraint, not infinite evidence.
        reason=('elongated counterpart: review' if r['shape_caution'] else 'accepted counterpart') if accepted else ('ambiguous global paths' if r is not None else 'no eligible unique counterpart')
        if t not in anchor.index:reason='anchor unavailable'
        if accepted:
            row=dict(r,association_margin=margin);selected.append(row)
        decisions.append(dict(frame=t,accepted=accepted,reason=reason,margin=margin))
    return pd.DataFrame(selected,columns=list(audit.columns)+['association_margin']),pd.DataFrame(decisions),audit


def associate_many(detections,anchors,requests,config=AssociationConfig(),unresolved_events=None):
    """Associate several continuum tracks without sharing an upper-layer mask.

    anchors has track_id/frame/x_px/y_px/area_px2. requests has anchor_track_id,
    reference_frame, seed_x_px and seed_y_px. Individual whole-sequence paths are
    proposed first. Any shared detection is rejected for all competing anchors,
    including at a reference frame; no greedy winner or merged identity is made.
    This conservative conflict check is not a joint multi-object optimiser.
    """
    if requests.anchor_track_id.duplicated().any():raise ValueError('One request per anchor track is required.')
    selected=[];decisions=[];audits=[]
    for _,request in requests.iterrows():
        track=request.anchor_track_id
        s,c,a=select_counterpart(detections,anchors[anchors.track_id==track],int(request.reference_frame),
            (request.seed_x_px,request.seed_y_px),config,unresolved_events)
        for table in (s,c,a):table['anchor_track_id']=track
        selected.append(s);decisions.append(c);audits.append(a)
    if not selected:return pd.DataFrame(),pd.DataFrame(),pd.DataFrame()
    s=pd.concat(selected,ignore_index=True);c=pd.concat(decisions,ignore_index=True);a=pd.concat(audits,ignore_index=True)
    conflicts=s.detection_id.duplicated(keep=False)
    for _,row in s[conflicts].iterrows():
        hit=(c.anchor_track_id==row.anchor_track_id)&(c.frame==row.frame)
        c.loc[hit,['accepted','reason']]=[False,'shared counterpart: unresolved']
        hit=(a.anchor_track_id==row.anchor_track_id)&(a.detection_id==row.detection_id)
        a.loc[hit,'association_reason']='shared counterpart: unresolved'
    return s[~conflicts].reset_index(drop=True),c,a
