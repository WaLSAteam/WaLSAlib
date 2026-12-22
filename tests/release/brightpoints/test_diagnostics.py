# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Sensitivity, exposure timing and multi-object exclusivity contracts."""
import unittest
import numpy as np
import pandas as pd
from WaLSAlib.brightpoints import *

class DiagnosticTests(unittest.TestCase):
    def test_fraction_sensitivity_is_monotone(self):
        y,x=np.indices((96,96));image=10+4*np.exp(-((x-48)**2+(y-48)**2)/8)
        table=boundary_sensitivity(image,(48,48))
        assert table.area_px2.notna().all()
        assert np.all(np.diff(table.area_px2)<=0)
        assert np.allclose(table.x_px,48)

    def test_time_pairing_is_unique_and_leaves_gaps(self):
        table=match_times([0,2,4,6],[.1,2.2,6.1],.25)
        assert list(table.status)==['matched','matched','unmatched','matched']
        assert not table.diagnostic_frame.dropna().duplicated().any()
        assert np.allclose(table.offset_s.dropna(),[.1,.2,.1])
        with self.assertRaises(ValueError):match_times([0,0],[1],1)

    def test_shared_upper_counterpart_is_not_merged(self):
        rows=[];anchors=[]
        for t in range(5):
            rows.append(dict(frame=t,detection_id=t,x_px=40.,y_px=40.,area_px2=20,usable=True,
                             edge=False,ridge=False,aspect_ratio=1.2,scale_px=2.))
            for k in (0,1):anchors.append(dict(track_id=k,frame=t,x_px=40+k,y_px=40.,area_px2=20))
        requests=pd.DataFrame([dict(anchor_track_id=k,reference_frame=2,seed_x_px=40,seed_y_px=40) for k in (0,1)])
        s,c,a=associate_many(pd.DataFrame(rows),pd.DataFrame(anchors),requests)
        assert s.empty and not c.accepted.any()
        assert (c.reason=='shared counterpart: unresolved').all()

    def test_temporal_support_keeps_measurements_unchanged(self):
        table=pd.DataFrame(dict(track_id=[0,0,0,1],frame=[0,1,2,0],time_s=[0,1,2,0]))
        before=table.copy(deep=True);flags=assess_tracks(table,min_samples=3)
        assert list(flags.supported)==[True,False]
        pd.testing.assert_frame_equal(table,before)

    def test_contested_blend_remains_quarantined_next_frame(self):
        # Two histories, two observations; one observation is contested while
        # the survivor appears unambiguous. A one-peak next frame must stay blocked.
        rows=[]
        for t,points in enumerate(([(40,1),(46,1)],[(42,1),(44,3)],[(43,3)])):
            for x,area in points:
                rows.append(dict(frame=t,detection_id=len(rows),x_px=x,y_px=48,area_px2=10*area,
                                 residual_peak=1.,usable=True))
        d=pd.DataFrame(rows);a,_,events=link_sequence(d,LinkConfig(max_step=5,max_gap=3))
        assert 2 in events.frame.values
        assert not (a.frame==2).any()
