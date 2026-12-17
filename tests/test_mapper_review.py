import tempfile
from pathlib import Path
from unittest import TestCase
import anndata as ad
import numpy as np
import pandas as pd

from spatialtx_desktop import workflow as w
from spatialtx_desktop.mapper_review import audit, export, summary


class MapperReviewTest(TestCase):
    def setUp(self):
        self.a = ad.AnnData(np.array([[0,0],[4,0],[3,6],[20,1],[1,8]],float),
            var=pd.DataFrame(index=["CUSTOM1","CUSTOM2"]))
        self.a.obsm["spatial"] = np.array([[0,0],[1,0],[0,1],[1,1],[2,2]],float)
        self.a.obs["in_tissue"] = [1,1,1,0,1]
        self.a.uns["spatial"] = {"lib":dict(images={"hires":np.ones((2,2,3))},
            scalefactors={"tissue_hires_scalef":1.})}
        self.c,self.s=["CUSTOM1"],["CUSTOM2"]
        self.opt=w.ScoringOptions(input_scale="raw_counts")

    def test_no_mutation(self):
        _,fields=w.score_adata(self.a,self.c,self.s,options=self.opt)
        before=fields["R"].copy()
        df,meta,_=audit(self.a,fields,self.opt)
        np.testing.assert_equal(fields["R"],before)
        self.assertEqual(meta["both_zero"],1)
        self.assertEqual(meta["off_tissue"],1)
        self.assertEqual(meta["frame_outside"],1)
        self.assertTrue(df.R_review.iloc[[0,3,4]].isna().all())

    def test_processed_scale(self):
        opt=w.ScoringOptions(input_scale="processed")
        _,fields=w.score_adata(self.a,self.c,self.s,options=opt)
        df,meta,_=audit(self.a,fields,opt)
        self.assertIsNone(meta["both_zero"])
        self.assertTrue(df.R_review.isna().all())

    def test_layer_and_no_image(self):
        self.a.layers["mycounts"]=self.a.X.copy()
        self.a.X[:]=8
        self.a.uns.clear()
        opt=w.ScoringOptions(input_scale="raw_counts",input_layer="mycounts")
        _,fields=w.score_adata(self.a,self.c,self.s,options=opt)
        df,meta,_=audit(self.a,fields,opt)
        self.assertEqual(meta["both_zero"],1)
        self.assertIsNone(meta["frame_outside"])
        self.assertTrue(df.in_frame.isna().all())

    def test_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"custom.h5ad"
            self.a.write_h5ad(p)
            _,d=w.run_batch([p],tmp,self.c,self.s,options=self.opt)
            self.assertNotIn("barcode",pd.read_csv(d.iloc[0].mapper_review_csv))
            self.assertEqual(d.iloc[0].mapper_review_html,"")
            _,d=w.run_batch([p],tmp,self.c,self.s,c_q=.7,options=self.opt,embed_tissue=True)
            h=Path(d.iloc[0].mapper_review_html).read_text(encoding="utf8")
            self.assertIn("CUSTOM1",h)
            self.assertIn("base64,iVBOR",h)
            self.assertIn("0.7,",h)
            self.assertEqual(d.iloc[0].mapper_frame_outside,1)
            self.assertIn("check_bounds",summary(d.iloc[0]))

    def test_invalid_scale_keeps_legacy_output(self):
        self.a.uns["spatial"]["lib"]["scalefactors"].clear()
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"invalid.h5ad"
            self.a.write_h5ad(p)
            _,d=w.run_batch([p],tmp,self.c,self.s,embed_tissue=True)
            self.assertEqual(d.iloc[0].status,"ok")
            self.assertIn("scale",d.iloc[0].mapper_review_error)
            self.assertTrue(Path(d.iloc[0].spatial_map_png).is_file())
