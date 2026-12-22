# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""One-to-one detection, boundary-overlap and track-association metrics.

Supply independent truth positions and optional masks for comparison.
"""
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


def evaluate(result,truth,truth_masks=None,match_radius_px=3.):
    """Evaluate assigned observations against visible truth; retain all errors.

    Distance gates are applied before assignment. Unresolved truth contributes
    to all-visible recall, but only geometrically resolved truth contributes to
    identity purity, IoU, area bias and resolved recall. An unmatched assigned
    observation counts as a false positive, including on an empty truth frame.
    """
    if not np.isfinite(match_radius_px) or match_radius_px<=0:raise ValueError('Positive finite matching radius required.')
    active=truth.loc[truth.visible.astype(bool)].copy() if 'visible' in truth else truth.copy()
    if 'resolved' not in active:active['resolved']=True
    matches=[];false_positive=0
    for t in range(result.shape[0]):
        g=active[active.frame==t];d=result.tracks[result.tracks.frame==t]
        if g.empty or d.empty:
            false_positive+=len(d);continue
        cost=cdist(g[['x_px','y_px']],d[['x_px','y_px']])
        gated=np.where(cost<=match_radius_px,cost,1e9)
        # A missed truth must cost more than every possible legal match combined.
        # This gives maximum-cardinality gated matching before distance minimisation.
        augmented=np.c_[gated,np.full((len(g),len(g)),(len(g)+1)*(match_radius_px+1))]
        ii,jj=linear_sum_assignment(augmented);matched=0
        for i,j in zip(ii,jj):
            if j>=len(d) or cost[i,j]>match_radius_px:continue
            matched+=1;r=d.iloc[j];q=g.iloc[i];iou=np.nan;bias=np.nan
            if q.resolved and truth_masks is not None:
                observed=result.masks[int(r.detection_id)];known=truth_masks[int(t),int(q.identity)]
                intersection=len(np.intersect1d(observed,known));iou=intersection/(len(observed)+len(known)-intersection)
                bias=len(observed)/len(known)-1
            matches.append(dict(frame=t,identity=int(q.identity),track_id=int(r.track_id),detection_id=int(r.detection_id),
                                resolved=bool(q.resolved),error_px=float(cost[i,j]),iou=iou,relative_area_bias=bias))
        false_positive+=len(d)-matched
    m=pd.DataFrame(matches,columns=['frame','identity','track_id','detection_id','resolved','error_px','iou','relative_area_bias'])
    resolved=m[m.resolved.astype(bool)];mixed=0;switches=0
    for _,g in resolved.groupby('track_id'):
        g=g.sort_values('frame');mixed+=int(g.identity.nunique()>1)
        switches+=int((g.identity.diff().dropna()!=0).sum())
    fragments=[int(resolved[resolved.identity==i].track_id.nunique()) for i in active.identity.unique()]
    tp=len(m);fn=len(active)-tp
    def median(column):return float(resolved[column].median()) if len(resolved) and resolved[column].notna().any() else None
    summary=dict(true_positives=tp,false_positives=false_positive,false_negatives=fn,
        precision=tp/(tp+false_positive) if tp+false_positive else None,
        recall=tp/len(active) if len(active) else None,
        resolved_recall=len(resolved)/int(active.resolved.sum()) if active.resolved.sum() else None,
        median_localisation_error_px=median('error_px'),median_core_iou=median('iou'),median_relative_area_bias=median('relative_area_bias'),
        mixed_identity_tracks=mixed,identity_changes_within_tracks=switches,
        fragments_per_truth=fragments,assigned_samples=len(result.tracks),truth_visible_samples=len(active))
    return summary,m
