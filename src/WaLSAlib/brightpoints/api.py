# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Array-first public interface; computation has no filesystem side effects."""
from dataclasses import dataclass,asdict
import numpy as np
import pandas as pd
from .detection import DetectionConfig,detect_sequence
from .linking import LinkConfig,link_sequence
from .properties import physical_properties,summarise_tracks
from .validation import timestamps
from . import __version__


@dataclass
class TrackingResult:
    """Measurements and mask geometry for one diagnostic.

    Each row in detections addresses masks[detection_id] in the cutout grid.
    The tracks table adds temporal identities to the assigned observations.
    Coordinates in both tables include the cutout origin. A label image uses
    one-based detection labels so that zero can represent background."""
    detections: pd.DataFrame
    masks: tuple
    tracks: pd.DataFrame
    links: pd.DataFrame
    events: pd.DataFrame
    summary: pd.DataFrame
    shape: tuple
    origin: tuple
    provenance: dict

    def label_image(self,frame,assigned_only=False):
        """Return cutout labels: zero background, detection_id + 1 for each mask."""
        if not isinstance(frame,(int,np.integer)) or not 0<=frame<self.shape[0]:
            raise ValueError('frame outside result shape.')
        labels=np.zeros(self.shape[1:],np.int32)
        rows=self.tracks if assigned_only else self.detections
        for _,r in rows[rows.frame==frame].iterrows():
            identifier=int(r.detection_id);pixels=self.masks[identifier]
            if np.any(labels.ravel()[pixels]):raise ValueError('Overlapping result masks.')
            labels.ravel()[pixels]=identifier+1
        return labels


def analyse(cube,detection=DetectionConfig(),linking=LinkConfig(),*,times_s=None,
            pixel_size_km=None,origin=(0,0),valid_mask=None,max_velocity_interval_s=None,
            temporal_refinement=True,area_ratio=1.5,position_radii=1.0,min_dip=0.10):
    """Detect bright points in one [y, x] image or track a [time, y, x] sequence.

    A single image is returned as frame 0, with a length-one time axis.

    Memory-mapped arrays are processed one frame at a time; outputs retain all
    masks and measured candidates. max_step is pixels per median sampling
    interval when physical times are supplied; actual intervals scale its gate.
    Temporal refinement needs at least three frames. When enabled, inspect
    cores reaching area_ratio times the neighbouring median area or displaced
    by position_radii equivalent radii. Require two peaks with a relative
    saddle drop of at least min_dip and a unique continuation. Only
    consecutive samples provide evidence.
    temporal_status records unchecked, unchanged, review, split or ambiguous.
    Review retains the measurement. Ambiguous detections remain unassigned.
    No cross-diagnostic identity, magnetic classification or interpolation is
    implied. Supply aligned bands separately, then call select_counterpart.
    """
    ndim = getattr(cube, 'ndim', None)
    if ndim == 2:
        cube = cube[np.newaxis, ...]
    elif ndim != 3:
        raise ValueError('Expected an image [y, x] or a sequence [time, y, x].')
    if (not isinstance(temporal_refinement, (bool, np.bool_)) or
            not np.isfinite([area_ratio,position_radii,min_dip]).all() or
            area_ratio <= 1 or position_radii <= 0 or not 0 < min_dip < 1):
        raise ValueError('Invalid temporal refinement settings.')
    times=timestamps(times_s,len(cube))
    d,masks=detect_sequence(cube,detection,origin,valid_mask)
    link_times = times if times_s is not None else None
    first = link_sequence(d, linking, times_s=link_times)
    refine_temporally = bool(temporal_refinement and len(cube) >= 3)
    if refine_temporally:
        from .temporal import refine_and_link
        first = refine_and_link(cube, d, masks, first, detection, linking, times, link_times,
                                origin, valid_mask, area_ratio, position_radii, min_dip)
    a, links, events = first
    if times_s is not None:a['time_s']=times[a.frame.to_numpy(dtype=int)]
    if pixel_size_km is not None:
        if times_s is None:raise ValueError('Physical properties require physical times_s.')
        a=physical_properties(a,times,pixel_size_km,max_velocity_interval_s)
    masks=tuple(masks)
    for mask in masks:mask.setflags(write=False)
    provenance=dict(schema_version=1,software_version=__version__,shape=list(cube.shape),origin=list(origin),
        temporal_refinement=refine_temporally, area_ratio=area_ratio,
        position_radii=position_radii, min_dip=min_dip,
        detection=asdict(detection),linking=asdict(linking),times_s=times.tolist() if times_s is not None else None,
        pixel_size_km=np.asarray(pixel_size_km).tolist() if pixel_size_km is not None else None,
        max_velocity_interval_s=max_velocity_interval_s,masked_input=valid_mask is not None,
        centroid='residual-intensity weighted; raw intensity centroid is supplied separately',
        area='fractional core above the fitted background in a measured watershed basin',
        eccentricity='binary-mask second moments on the pixel grid (0 circular, 1 collinear)',
        intensity='unchanged source-image units; sum_I is not calibrated magnetic or radiative flux',
        positions='full-field pixels; mask indices and labels are relative to the cutout',
        time='seconds when supplied, otherwise frame indices',
        limits='Intensity features; magnetic identity and physical lifetimes are not inferred.')
    return TrackingResult(d,masks,a,links,events,summarise_tracks(a),tuple(cube.shape),tuple(origin),provenance)
