# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Frozen controlled-scene fixtures; no plotting, FITS or filesystem side effects."""
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


def synthetic(kind,seed=5):
    rng=np.random.default_rng(seed);nt=49;ny=96;nx=96;y,x=np.indices((ny,nx));images=[];truth=[]
    for t in range(nt):
        if kind=='crossing':points=[(26+.9*t,46),(70-.9*t,50)]
        elif kind=='unresolved':points=[(26+.9*t,48),(70-.9*t,48)]
        elif kind=='bounce':
            phase=min(t,48-t);points=[(26+.9*phase,48),(70-.9*phase,48)]
        else:points=[(33+.35*t,42),(66-.15*t,58)]
        image=10+.01*x+.015*y
        if kind in ('crossing','unresolved','bounce'):
            image=image+3*np.exp(-((x-(15+1.4*t))**2+(y-48)**2)/(2*13**2))
        for k,(cx,cy) in enumerate(points):
            amp=4 if not(kind=='dropout' and k==0 and 20<=t<=22) else 0
            image=image+amp*np.exp(-((x-cx)**2+(y-cy)**2)/(2*1.5**2))
            truth.append(dict(frame=t,identity=k,x=cx,y=cy,visible=amp>0))
        images.append(image+rng.normal(0,.08,(ny,nx)))
    return np.array(images),pd.DataFrame(truth)

def metrics(assigned,truth):
    matches=[]
    for t,g in truth.groupby('frame'):
        g=g[g.visible];d=assigned[assigned.frame==t]
        if len(g)==0 or len(d)==0:continue
        cost=cdist(g[['x','y']],d[['x_px','y_px']])
        ii,jj=linear_sum_assignment(cost)
        for i,j in zip(ii,jj):
            if cost[i,j]<3:matches.append((t,int(g.iloc[i].identity),int(d.iloc[j].track_id),float(cost[i,j])))
    m=pd.DataFrame(matches,columns=['frame','identity','track_id','error'])
    switches=0;fragments=[]
    for _,g in m.groupby('identity'):
        g=g.sort_values('frame');switches+=int((g.track_id.diff().dropna()!=0).sum());fragments.append(int(g.track_id.nunique()))
    label_changes=switches;switches=0;purity=[]
    for _,g in m.groupby('track_id'):
        purity.append(int(g.identity.nunique()))
        switches+=int((g.sort_values('frame').identity.diff().dropna()!=0).sum())
    return dict(matched_samples=len(m),visible_truth_samples=int(truth.visible.sum()),coverage=len(m)/max(1,int(truth.visible.sum())),
                identity_switches=switches,label_changes_per_truth=label_changes,fragments_per_truth=fragments,mixed_identity_tracks=sum(n>1 for n in purity),
                median_localisation_error_px=float(m.error.median()) if len(m) else None)

def ridge_sequence(seed):
    rng=np.random.default_rng(seed);cube=[];y,x=np.indices((128,128))
    for t in range(24):
        ridge=5*np.exp(-((x-55-.2*t)**2/(2*15**2)+(y-58)**2/(2*2.5**2)))*(1+.12*np.cos(x/4+t/8))
        compact=4*np.exp(-((x-84)**2+(y-84)**2)/(2*2**2))
        cube.append(10+.01*x+ridge+compact+rng.normal(0,.08,x.shape))
    return np.array(cube)
