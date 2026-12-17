import json
from pathlib import Path
from unittest import TestCase
import anndata as ad
import numpy as np
import pandas as pd
from spatialtx_desktop.tissue_review import review, lattice, export_review, contrast
from spatialtx_desktop.workflow import DEFAULT_C_GENES,DEFAULT_S_GENES,score_adata
from spatialtx_desktop.tissue_reference import EPITHELIAL, features, predict
from benchmark_her2 import metrics
import tempfile


def fixture():
    genes=DEFAULT_C_GENES+DEFAULT_S_GENES+EPITHELIAL+["OTHER"]
    a=ad.AnnData(np.random.default_rng(31).integers(0,60,(9,len(genes))).astype(float),
                 var=pd.DataFrame(index=genes))
    a.obs["array_row"]=np.repeat(range(3),3)
    a.obs["array_col"]=np.tile(range(3),3)
    a.obsm["spatial"]=np.array([(4*x,4*y) for y in range(3) for x in range(3)],float)
    a.X[0,:12]=0
    return a


class TissueReviewTests(TestCase):
    def test_legacy_and_zero(self):
        a=fixture()
        _,orig=score_adata(a,DEFAULT_C_GENES,DEFAULT_S_GENES)
        s,e,q,_=review(a,"square",True)
        np.testing.assert_equal(s.legacy_interface.to_numpy(),orig["interface"])
        self.assertTrue(np.isnan(s.R.iloc[0]))
        self.assertFalse(s.interface.iloc[0])
        self.assertTrue(np.isnan(s.G.iloc[0]))
        self.assertEqual(len(e),12)
        self.assertIsNone(q["outside"])

    def test_geometry(self):
        a=fixture()
        a.uns['spatial']={'a':dict(images={'hires':np.ones((4,4,3))},scalefactors={'tissue_hires_scalef':.5})}
        s,e,q,_=review(a,'square')
        self.assertEqual(q["outside"],5)
        self.assertEqual(e.eligible.sum(),4)
        self.assertFalse(s.interface[~s.valid].any())
        a.uns['spatial']['b']={}
        with self.assertRaises(ValueError): review(a,'square')

    def test_invalid(self):
        a=fixture()
        a.X[1,0]=.25
        with self.assertRaises(ValueError): review(a,'square')
        a=fixture()
        a.obs['pxl_col_in_fullres']=a.obsm['spatial'][:,1]
        with self.assertRaises(ValueError): review(a,'square')
        with self.assertRaises(ValueError): review(fixture(),'visium')

    def test_island(self):
        a=fixture()
        a.obs.loc['0','array_row']=20
        a.X[0,0]=40
        a.X[0,6]=40
        s,e,q,_=review(a,'square')
        self.assertEqual(s.neighbors.iloc[0],0)
        self.assertTrue(np.isnan(s.G.iloc[0]))
        self.assertFalse(s.interface.iloc[0])
        i,j=lattice(np.array([[0,0],[0,2],[1,1],[1,5]]),"visium")
        self.assertEqual(len(i),3)

    def test_contrast(self):
        u=np.array([1.,0.])
        v=u[::-1]
        d=np.ones(2,bool)
        i,j=np.array([0]),np.array([1])
        self.assertEqual(contrast(u,v,d,d,i,j,True)[0],1.)
        self.assertEqual(contrast(u,u,d,d,i,j,True)[0],0.)
        self.assertEqual(contrast(u,v,~d,d,i,j,True)[0],0.)

    def test_export(self):
        result=review(fixture(),'square')
        with tempfile.TemporaryDirectory() as tmp:
            path=export_review(result,Path(tmp)/"demo","</script><script>alert(1)")
            self.assertNotIn("</script><script>alert(1)",path.read_text(encoding="utf8"))
            with self.assertRaises(FileExistsError): export_review(result,path.parent,"two")

    def test_tie(self):
        m=metrics([1,0,0,0],[1.,1.,1.,1.],.25)
        self.assertEqual(m["TP"],.25)
        self.assertEqual(m["AP"],.25)

    def test_no_annotation_leak(self):
        a=fixture()
        s,e,q,im=review(a,"square",True)
        model=json.loads((Path(__file__).resolve().parents[1]/"spatialtx_desktop/her2_reference.json").read_text())
        predict(features(a,s,e),s,e,model)
        before=e.reference_CS.copy()
        s['pathology']='invasive cancer'
        predict(features(a,s,e),s,e,model)
        np.testing.assert_allclose(before,e.reference_CS)
