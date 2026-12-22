# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Meaningful invariant and controlled-encounter regression tests."""
import unittest
import numpy as np
from WaLSAlib.brightpoints import DetectionConfig,LinkConfig,detect_sequence,link_sequence
from WaLSAlib.brightpoints.properties import physical_properties
from .fixtures import synthetic,metrics

class Encounters(unittest.TestCase):
    def test_held_out_noise_realisations(self):
        for seed in (17,29):
            for kind in ('crossing','unresolved','bounce','dropout'):
                with self.subTest(seed=seed,kind=kind):
                    cube,truth=synthetic(kind,seed)
                    d,masks=detect_sequence(cube,DetectionConfig(background_sigma=6))
                    a,links,events=link_sequence(d,LinkConfig(max_step=4,prediction_gate=3,max_gap=5))
                    m=metrics(a,truth)
                    self.assertEqual(m['mixed_identity_tracks'],0)
                    self.assertGreater(m['coverage'],.85)
                    self.assertFalse(a.detection_id.duplicated().any())
                    self.assertFalse(a.duplicated(['track_id','frame']).any())
                    p=physical_properties(a,np.arange(len(cube))*3.,10.)
                    gaps=p.groupby('track_id').frame.diff()!=1
                    self.assertTrue(p.loc[gaps,'speed_km_s'].isna().all())
                    if kind in ('unresolved','bounce'):
                        self.assertGreater(len(events),0)
                        self.assertTrue((~links.identity_accepted).any())
    def test_masks_are_disjoint_and_photometry_is_original(self):
        cube,_=synthetic('crossing');before=cube.copy()
        d,masks=detect_sequence(cube,DetectionConfig(background_sigma=6))
        for t,g in d.groupby('frame'):
            occupancy=np.zeros(cube.shape[1:],int)
            for _,r in g.iterrows():
                pixels=masks[int(r.detection_id)];occupancy.ravel()[pixels]+=1
                self.assertAlmostEqual(r.mean_I,cube[int(t)].ravel()[pixels].mean())
                self.assertEqual(r.area_px2,len(pixels))
            self.assertLessEqual(occupancy.max(),1)
        self.assertTrue(np.array_equal(before,cube))
    def test_ridge_filter_preserves_compact_sources(self):
        from .fixtures import ridge_sequence
        for seed in (41,73):
            d,_=detect_sequence(ridge_sequence(seed))
            g=d[d.usable]
            self.assertEqual(int(((abs(g.y_px-58)<8)&(abs(g.x_px-58)<30)).sum()),0)
            self.assertEqual(int((np.hypot(g.x_px-84,g.y_px-84)<3).sum()),24)

    def test_empty_sequence(self):
        d,masks=detect_sequence(np.ones((4,80,80)))
        a,links,events=link_sequence(d)
        self.assertEqual(len(a),0)

if __name__=='__main__':unittest.main(verbosity=2)

"""Association gates must not resize masks or reward unrelated bright objects."""
import unittest
import numpy as np
import pandas as pd
from WaLSAlib.brightpoints.association import AssociationConfig,select_counterpart


def scene(duplicate=False):
    anchor=pd.DataFrame([dict(frame=t,x_px=10+t,y_px=20.,area_px2=50) for t in range(9)])
    rows=[]
    for t in range(9):
        for k,dx,area in [(0,1.,60),(1,4.,2000),(2,20.,60)]+([(3,1.,60)] if duplicate else []):
            rows.append(dict(frame=t,detection_id=10*t+k,x_px=10+t+dx,y_px=20.,area_px2=area,
                             usable=True,edge=False,ridge=False,aspect_ratio=1.2,scale_px=3.))
    return pd.DataFrame(rows),anchor

class AssociationChecks(unittest.TestCase):
    def test_size_offset_and_original_geometry(self):
        d,a=scene();before=d.copy(deep=True)
        selected,decisions,audit=select_counterpart(d,a,4,(15,20))
        self.assertEqual(len(selected),9)
        self.assertTrue((selected.detection_id%10==0).all())
        self.assertTrue((audit[audit.detection_id%10==1].association_reason=='cross-diagnostic area ratio').all())
        self.assertTrue((audit[audit.detection_id%10==2].association_reason=='cross-diagnostic offset').all())
        pd.testing.assert_frame_equal(before,d)
    def test_indistinguishable_paths_are_not_forced(self):
        d,a=scene(True)
        selected,decisions,_=select_counterpart(d,a,4,(15,20))
        self.assertEqual(list(selected.frame),[4])
        self.assertTrue((decisions[decisions.frame!=4].reason=='ambiguous global paths').all())
    def test_missing_anchor_stays_missing(self):
        d,a=scene();a=a[a.frame!=2]
        selected,decisions,_=select_counterpart(d,a,4,(15,20))
        self.assertNotIn(2,selected.frame.values)
        self.assertEqual(decisions.loc[2,'reason'],'anchor unavailable')
    def test_cross_layer_gate_cannot_rescue_unresolved_blend(self):
        d,a=scene();events=pd.DataFrame({'detection_id':[30]})
        selected,decisions,audit=select_counterpart(d,a,4,(15,20),unresolved_events=events)
        self.assertNotIn(3,selected.frame.values)
        self.assertEqual(audit.loc[audit.detection_id==30,'association_reason'].iloc[0],'unresolved temporal encounter')
    def test_relaxed_height_is_explicit(self):
        d,a=scene();d=d[d.detection_id%10==0].copy();d.x_px+=12
        with self.assertRaises(ValueError):select_counterpart(d,a,4,(27,20))
        selected,_,_=select_counterpart(d,a,4,(27,20),AssociationConfig(large_height_separation=True))
        self.assertEqual(len(selected),9)

    def test_elongation_is_review_only_and_ridges_stay_rejected(self):
        d,a=scene();d=d[d.detection_id%10==0].copy()
        d['usable']=False;d['aspect_ratio']=3.4
        selected,decisions,_=select_counterpart(d,a,4,(15,20))
        self.assertEqual(len(selected),9)
        self.assertTrue(selected.shape_caution.all())
        self.assertTrue((decisions.reason=='elongated counterpart: review').all())
        with self.assertRaises(ValueError):
            select_counterpart(d,a,4,(15,20),AssociationConfig(allow_elongated_review=False))
        d['ridge']=True
        with self.assertRaises(ValueError):select_counterpart(d,a,4,(15,20))

    def test_fine_markers_keep_two_measured_cores_disjoint(self):
        from WaLSAlib.brightpoints.detection import DetectionConfig,detect_sequence
        y,x=np.indices((128,128));rng=np.random.default_rng(103)
        image=10+4*np.exp(-((x-60)**2+(y-64)**2)/8)+4*np.exp(-((x-66)**2+(y-64)**2)/8)+rng.normal(0,.03,x.shape)
        cfg=DetectionConfig(noise_sigma=1.6,marker_sigma=.8,background_kind='boxcar')
        d,masks=detect_sequence(image[None],cfg);compact=d[d.usable]
        self.assertEqual(len(compact),2)
        for centre in (60,66):
            self.assertLess(np.hypot(compact.x_px-centre,compact.y_px-64).min(),1)
        self.assertTrue(compact.deblended.all())
        occupancy=np.zeros(image.size,int)
        for _,r in d.iterrows():
            pixels=masks[int(r.detection_id)];occupancy[pixels]+=1
            self.assertAlmostEqual(r.mean_I,image.ravel()[pixels].mean())
        self.assertLessEqual(occupancy.max(),1)

    def test_fine_marker_configuration_rejects_bright_ridges(self):
        from .fixtures import ridge_sequence
        from WaLSAlib.brightpoints.detection import DetectionConfig,detect_sequence
        cfg=DetectionConfig(noise_sigma=1.6,marker_sigma=.8,background_kind='boxcar')
        for seed in (41,73):
            d,_=detect_sequence(ridge_sequence(seed),cfg);g=d[d.usable]
            self.assertEqual(int(((abs(g.y_px-58)<8)&(abs(g.x_px-58)<30)).sum()),0)
            self.assertEqual(int((np.hypot(g.x_px-84,g.y_px-84)<3).sum()),24)

    def test_fine_marker_encounters_do_not_mix_identities(self):
        from .fixtures import synthetic,metrics
        from WaLSAlib.brightpoints import DetectionConfig,LinkConfig,detect_sequence,link_sequence
        cfg=DetectionConfig(noise_sigma=1.6,marker_sigma=.8,background_kind='boxcar')
        for seed in (17,29):
            for kind in ('crossing','unresolved','bounce','dropout'):
                with self.subTest(seed=seed,kind=kind):
                    cube,truth=synthetic(kind,seed)
                    d,_=detect_sequence(cube,cfg)
                    a,_,_=link_sequence(d,LinkConfig(max_step=4,prediction_gate=3,max_gap=5))
                    m=metrics(a,truth)
                    self.assertEqual(m['mixed_identity_tracks'],0)
                    self.assertGreater(m['coverage'],.9)
                    self.assertFalse(a.duplicated(['track_id','frame']).any())

if __name__=='__main__':unittest.main(verbosity=2)
