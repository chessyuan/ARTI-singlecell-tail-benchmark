import unittest
import math
import numpy as np
import pandas as pd
from scipy import sparse
from src.metrics import normalize, once, score, finite_cutoff, pair_sets, icc21, control_roles, METRICS, null_diagnostics

class MetricsTest(unittest.TestCase):
    def test_library_size_and_no_mutation(self):
        x=sparse.csr_matrix([[1,2,7],[2,4,14]],dtype=np.float32)
        y=normalize(x).toarray()
        np.testing.assert_allclose(y[0],y[1])
        np.testing.assert_allclose(np.expm1(y).sum(1),[10000,10000],rtol=1e-5)
        np.testing.assert_equal(x.toarray(),[[1,2,7],[2,4,14]])

    def test_translation_not_dispersion(self):
        z=np.array([[0,0],[1,1],[2,0],[3,3],[4,1]],dtype=float)
        zz=np.vstack([z,z+8.0])
        s=once(zz,zz,np.arange(5),np.arange(5,10))
        np.testing.assert_allclose(s[:4],0,atol=1e-12)
        self.assertGreater(s[4],0)
        self.assertGreater(s[5],0)

    def test_scale_change(self):
        z=np.array([[0,0],[1,1],[2,0],[3,3],[4,1]],dtype=float)
        zz=np.vstack([2*z,z])
        s=once(zz,zz,np.arange(5),np.arange(5,10))
        np.testing.assert_allclose(s[:4],math.log(2),atol=1e-12)

    def test_no_pseudo_well(self):
        z=np.random.default_rng(2).normal(size=(90,5))
        t=np.arange(45);c=np.arange(45,90)
        a=score(z,z,t,c,40,"fixed")
        b=score(z,z,t,c,40,"fixed")
        self.assertEqual(a,b)
        with self.assertRaises(ValueError):
            score(z,z,t,t,40,"invalid")
        with self.assertRaises(ValueError):
            score(z,z,t[:39],c,40,"invalid")

    def test_dose_match(self):
        rows=[]
        for ss,dose,unit in [("a",1,"uM"),("a",2,"uM"),("b",1,"uM"),("b",2,"nM")]:
            rows.append(dict(dataset="X",size=40,stratum="x",line="x",drug="d",
                             dose=dose,unit=unit,**{"set":ss},**{m:1. for m in METRICS}))
        p=pair_sets(pd.DataFrame(rows),["a","b"])
        self.assertEqual(len(p),1)
        self.assertEqual(p.dose.iloc[0],1)

    def test_absolute_agreement(self):
        v=np.arange(1.,8.)
        self.assertAlmostEqual(icc21(v,v),1.)
        self.assertLess(icc21(v,v+10),1.)
        self.assertIsNone(icc21(v[:2],v[:2]))

    def test_finite_empirical_cutoff(self):
        self.assertIsNone(finite_cutoff(np.arange(18.)))
        self.assertEqual(finite_cutoff(np.arange(19.)),18.)
        self.assertEqual(finite_cutoff(np.arange(39.)),37.)

    def test_controls_have_distinct_roles(self):
        o=pd.DataFrame([{"control":True,"set":"A","stratum":"drug","well":w}
                        for w in ("b","a","c") for _ in range(50)])
        roles,t=control_roles(o,["A"],True)
        r=roles[("drug","A")]
        self.assertEqual(r["fit"][0],"a")
        self.assertEqual(r["baseline"][0],"b")
        self.assertEqual(r["null"][0][0],"c")
        self.assertEqual(len(set(t)&set(r["baseline"][1])),0)

if __name__=="__main__":unittest.main()
