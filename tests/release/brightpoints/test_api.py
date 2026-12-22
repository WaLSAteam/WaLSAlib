# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Public contracts, units, invalid pixels, timestamps and portable results."""
from pathlib import Path
import unittest,tempfile
import numpy as np
import pandas as pd
from WaLSAlib.brightpoints import *
from WaLSAlib.brightpoints.evaluation import evaluate


def cube():
    rng=np.random.default_rng(42);y,x=np.indices((96,96))
    return np.array([10+4*np.exp(-((x-42-t)**2+(y-48)**2)/6)+rng.normal(0,.02,x.shape) for t in range(6)])


class ApiTests(unittest.TestCase):
    def test_source_preservation_labels_and_raw_photometry(self):
        data=cube();before=data.copy();r=analyse(data,origin=(20,30))
        assert np.array_equal(data,before)
        for t in range(len(data)):
            labels=r.label_image(t)
            for _,q in r.detections[r.detections.frame==t].iterrows():
                pix=r.masks[int(q.detection_id)]
                assert np.all(labels.ravel()[pix]==int(q.detection_id)+1)
                self.assertAlmostEqual(q.mean_I,data[t].ravel()[pix].mean())
                self.assertAlmostEqual(q.sum_I,data[t].ravel()[pix].sum())
                assert q.raw_cog_x_px>20 and q.raw_cog_y_px>30

    def test_masked_pixels_are_not_measurements(self):
        data=cube();data[:,48,44]=np.nan;data[:,40,40]=1000
        valid=np.ones(data.shape,bool);valid[:,48,44]=False;valid[:,40,40]=False
        before=data.copy();r=analyse(data,valid_mask=valid)
        assert np.array_equal(data,before,equal_nan=True)
        for _,q in r.detections.iterrows():
            pix=r.masks[int(q.detection_id)]
            assert valid[int(q.frame)].ravel()[pix].all()
            if q.invalid_contact:assert not q.usable
            assert np.isfinite(q.mean_I)

    def test_masked_constant_has_zero_residual(self):
        data=np.ones((96,96))*17;valid=np.ones(data.shape,bool);valid[:,48]=False;data[~valid]=np.nan
        f=filter_frame(data,DetectionConfig(),valid)
        assert np.max(abs(f.residual))<1e-10
        r=analyse(np.stack([data,data]),valid_mask=valid)
        assert len(r.tracks)==0

    def test_input_validation(self):
        for bad in (np.zeros(4), np.ones((2,2,2))):
            with self.subTest(shape=bad.shape),self.assertRaises(ValueError):analyse(bad)
        for config in (DetectionConfig(noise_sigma=np.nan),DetectionConfig(scales=()),DetectionConfig(scales=(2,1)),
                       DetectionConfig(background_width=4),DetectionConfig(minimum_separation=1.5),
                       DetectionConfig(marker_sigma=2),DetectionConfig(prominence_noise=-1)):
            with self.subTest(config=config),self.assertRaises(ValueError):analyse(cube(),config)
        for times in ([0,1],[0,1,1,3,4,5],[0,1,2,np.nan,4,5]):
            with self.subTest(times=times),self.assertRaises(ValueError):analyse(cube(),times_s=times)
        with self.assertRaises(ValueError):analyse(cube(),pixel_size_km=10)
        with self.assertRaises(ValueError):analyse(cube(),valid_mask=np.ones((2,2),bool))
        with self.assertRaises(ValueError):analyse(cube()*np.nan)

    def test_irregular_clock_and_anisotropic_sampling(self):
        t=np.array([0.,1.,3.,4.,5.,8.]);rows=[]
        for k,time in enumerate(t):
            rows.append(dict(frame=k,detection_id=k,x_px=10+2*time,y_px=20+time,area_px2=5,
                             residual_peak=1.,usable=True,cov_xx_px2=2.,cov_yy_px2=3.))
        d=pd.DataFrame(rows);a,_,_=link_sequence(d,LinkConfig(max_step=4,prediction_gate=2),times_s=t)
        assert a.track_id.nunique()==1
        p=physical_properties(a,t,(3,5),max_interval_s=2.1)
        assert np.allclose(p.vx_km_s.dropna(),6.) and np.allclose(p.vy_km_s.dropna(),5.)
        assert p.loc[p.frame==5,'speed_km_s'].isna().all()
        assert np.allclose(p.area_km2,75.)
        assert np.allclose(p.radius_gyration_km,np.sqrt(2*9+3*25))

    def test_gap_velocity_and_observed_span(self):
        a=pd.DataFrame(dict(frame=[0,1,3],track_id=[0,0,0],x_px=[1,2,5],y_px=[1,1,1],area_px2=[3]*3))
        p=physical_properties(a,[0,2,4,6],10)
        assert np.isnan(p.speed_km_s.iloc[0]) and np.isnan(p.speed_km_s.iloc[2])
        assert p.speed_km_s.iloc[1]==5
        s=summarise_tracks(p).iloc[0]
        assert s.missing_frames==1 and s.observed_span_s==6

    def test_exports_roundtrip_and_tamper_detection(self):
        with tempfile.TemporaryDirectory() as name:
            path=Path(name);r=analyse(cube());save_result(r,path)
            loaded=load_result(path)
            assert np.array_equal(r.label_image(2),loaded.label_image(2))
            pd.testing.assert_frame_equal(r.detections,loaded.detections,check_dtype=False,check_exact=False)
            with self.assertRaises(FileExistsError):save_result(r,path)
            (path/'tracks.csv').write_text('corrupt')
            with self.assertRaisesRegex(ValueError,'Checksum'):load_result(path)

    def test_empty_exports(self):
        with tempfile.TemporaryDirectory() as name:
            r=analyse(np.ones((3,96,96)));save_result(r,name)
            loaded=load_result(name);assert loaded.detections.empty and loaded.tracks.empty

    def test_affine_intensity_scaling_preserves_masks(self):
        data=cube();a=analyse(data);b=analyse(7*data+31)
        assert len(a.masks)==len(b.masks)
        for x,y in zip(a.masks,b.masks):assert np.array_equal(x,y)
        assert np.allclose(a.detections.x_px,b.detections.x_px)

    def test_evaluation_counts_false_positives_on_empty_truth(self):
        r=analyse(cube());truth=pd.DataFrame(columns=['frame','identity','x_px','y_px','visible'])
        m,_=evaluate(r,truth)
        assert m['false_positives']==len(r.tracks) and m['recall'] is None

    def test_all_invalid_frame_is_empty(self):
        data=np.full((2,96,96),np.nan);r=analyse(data,valid_mask=np.zeros(data.shape,bool))
        assert r.detections.empty

    def test_duplicate_measurements_rejected(self):
        r=analyse(cube());d=r.detections
        with self.assertRaises(ValueError):link_sequence(pd.concat([d,d.iloc[:1]],ignore_index=True))

    def test_review_does_not_override_invalid_pixels(self):
        from .test_encounters import scene
        d,a=scene();d=d[d.detection_id%10==0].copy()
        d['usable']=False;d['aspect_ratio']=3.4;d['invalid_contact']=True
        with self.assertRaises(ValueError):select_counterpart(d,a,4,(15,20))

    def test_evaluation_maximises_gated_match_count(self):
        from types import SimpleNamespace
        tracks=pd.DataFrame(dict(frame=[0,0],x_px=[0.,-2.9],y_px=[0.,0.],detection_id=[0,1],track_id=[0,1]))
        truth=pd.DataFrame(dict(frame=[0,0],x_px=[0.,2.9],y_px=[0.,0.],identity=[0,1],visible=[True,True]))
        result=SimpleNamespace(shape=(1,1,1),tracks=tracks,masks=[])
        report,_=evaluate(result,truth,match_radius_px=3.)
        assert report['true_positives']==2 and report['false_negatives']==0

    def test_timestamps_do_not_require_spatial_calibration(self):
        r=analyse(cube(),times_s=np.arange(6)*2.)
        assert 'time_s' in r.tracks and 'area_km2' not in r.tracks
        assert (r.summary.observed_span_s>0).all()
