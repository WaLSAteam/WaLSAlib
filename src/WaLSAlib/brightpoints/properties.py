# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Physical measurements and observation summaries without filling temporal gaps."""
import numpy as np
import pandas as pd
from .validation import timestamps


def physical_properties(measurements, times_s, pixel_size_km, max_interval_s=None):
    """Convert an assigned table using scalar or (dx,dy) sampling in km.

    Velocities are backward finite differences, placed at the later time; they
    require consecutive frame indices and, optionally, a maximum time interval.
    Review-only observations have no velocities, nor does the following sample.
    No intensity calibration, LOS velocity or physical birth/death is inferred.
    """
    times=timestamps(times_s,len(times_s))
    size=np.asarray(pixel_size_km,float)
    if size.ndim==0:size=np.repeat(size,2)
    if size.shape!=(2,) or not np.isfinite(size).all() or np.any(size<=0):
        raise ValueError('pixel_size_km must be a positive scalar or (dx,dy).')
    if max_interval_s is not None and (not np.isfinite(max_interval_s) or max_interval_s<=0):
        raise ValueError('max_interval_s must be positive and finite.')
    out=measurements.copy()
    if out.empty:
        columns = ["time_s", "area_km2", "equivalent_diameter_km", "x_km", "y_km"]
        if {"cov_xx_px2", "cov_yy_px2"}.issubset(out) or (size[0] == size[1] and "radius_px" in out):
            columns.append("radius_gyration_km")
        columns.extend(["vx_km_s", "vy_km_s", "speed_km_s"])
        return out.assign(**{name: pd.Series(index=out.index, dtype=float) for name in columns})
    if out.frame.min()<0 or out.frame.max()>=len(times) or (out.frame%1!=0).any():
        raise ValueError('Frame outside the timestamp array.')
    if out.duplicated(['track_id','frame']).any():raise ValueError('Duplicate track/frame measurement.')
    dx,dy=size
    out['time_s']=times[out.frame.to_numpy(dtype=int)]
    out['area_km2']=out.area_px2*dx*dy
    out['equivalent_diameter_km']=2*np.sqrt(out.area_km2/np.pi)
    out['x_km']=out.x_px*dx;out['y_km']=out.y_px*dy
    # The trace of the spatial covariance is the squared radius of gyration.
    # Convert the two diagonal moments separately for rectangular pixels.
    if {'cov_xx_px2','cov_yy_px2'}.issubset(out.columns):
        out['radius_gyration_km']=np.sqrt(out.cov_xx_px2*dx**2+out.cov_yy_px2*dy**2)
    elif dx==dy and 'radius_px' in out:out['radius_gyration_km']=out.radius_px*dx
    out['vx_km_s']=np.nan;out['vy_km_s']=np.nan
    for _,g in out.groupby('track_id'):
        g=g.sort_values('frame');dt=g.time_s.diff();valid=g.frame.diff()==1
        if max_interval_s is not None:valid &= dt<=max_interval_s
        # A velocity needs two consecutive strict centres. A flagged position
        # therefore invalidates the interval on either side of that exposure.
        if 'shape_caution' in g:valid &= ~g.shape_caution & ~g.shape_caution.shift(1,fill_value=True)
        out.loc[g.index,'vx_km_s']=(g.x_km.diff()/dt).where(valid)
        out.loc[g.index,'vy_km_s']=(g.y_km.diff()/dt).where(valid)
    out['speed_km_s']=np.hypot(out.vx_km_s,out.vy_km_s)
    return out


def summarise_tracks(measurements):
    """Report observed spans and sample counts, distinct from physical lifetimes."""
    columns=['track_id','samples','first_frame','last_frame','missing_frames','observed_span_s','mean_area_km2','mean_I','mean_speed_km_s']
    rows=[]
    for track,g in measurements.groupby('track_id'):
        first=int(g.frame.min());last=int(g.frame.max())
        rows.append(dict(track_id=track,samples=len(g),first_frame=first,last_frame=last,
            missing_frames=last-first+1-len(g),observed_span_s=float(g.time_s.max()-g.time_s.min()) if 'time_s' in g else np.nan,
            mean_area_km2=float(g.area_km2.mean()) if 'area_km2' in g else np.nan,
            mean_I=float(g.mean_I.mean()) if 'mean_I' in g else np.nan,
            mean_speed_km_s=float(g.speed_km_s.mean()) if 'speed_km_s' in g else np.nan))
    return pd.DataFrame(rows,columns=columns)
