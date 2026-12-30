"""Regression tests including failure cases. No data downloads or simulated survey runs."""
from dataclasses import replace
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.calibration import options, fit
from src.detector import log_half_normal, weighted_score, sparse_score, METHODS
from src.project import Frame, evaluate as project, _remove_static
from src.statistics import _recorded_words, sample_indices, wilson, quantile
from src.tables import load_scores, read_table, obj, check_moments, Score
from src.transfer import evaluate
from src.followups import audit


class Arithmetic(unittest.TestCase):
    def test_ties(self):
        # The tied group would breach the second limit. Neither member may enter.
        items = [(8.,0),(7.,1),(7.,1),(6.,0)]
        self.assertEqual(list(options(items,[2,1])),[(8.,(0,0)),(7.5,(1,0))])
        self.assertEqual(list(options([], [0,0])),[(math.inf,(0,0))])
        equal = Score("O1",1,True,1,(0.,0.,0.,0.,3.),(18,.6))
        self.assertFalse(equal.hit("W",{"W":[1.,3.]}))

    def test_tails(self):
        self.assertAlmostEqual(log_half_normal(0,12),-.5*math.log(145),places=13)
        self.assertTrue(math.isfinite(log_half_normal(-5000,9)))
        # Direct, scaled midpoint quadrature of the half-normal integral.
        for x in (-13.,-4.,1.,7.):
            h = .00005
            shift = max(x,0.)**2 / 2
            z = math.fsum(math.exp(x*t - .5*(1+1/81)*t*t - shift)
                          for t in ((i+.5)*h for i in range(400000)))
            got = math.log(h*z*math.sqrt(2/math.pi)/9)+shift
            self.assertAlmostEqual(got,log_half_normal(x,9),delta=5e-8)

    def test_baselines(self):
        # With zero nuisance overlap, the sparse profile attains the direct maximum.
        self.assertAlmostEqual(sparse_score(3.56,4.,1.,[.2]*20,[0.]*20),3.56,places=12)
        self.assertEqual(weighted_score([(-1.,1.,0.),(-1.,1.,0.)]),0.)
        self.assertGreater(weighted_score([(5.,1.,0.),(5.,1.,0.)]),
                           weighted_score([(10.,1.,0.),(0.,1.,0.)]))
        with self.assertRaises(ValueError):
            weighted_score([(1.,1.,-.1),(1.,1.,0.)])
        self.assertEqual(_remove_static([4.,6.],[[1.,0.],[0.,1.]],3.),[3.,4.5])

    def test_prepared_frame_validation(self):
        # Algebraic zero-input smoke test, without a moving-source injection.
        f = Frame(((0.,)*81,)*2,((0.,0.),)*2,(0.,0.),((1.,0.),(0.,1.)),1.,1.,1.,1.,.1)
        ans,branch = project([f]*3+[None]+[f]*4)
        self.assertEqual(branch,0)
        self.assertEqual(ans,dict.fromkeys(METHODS,0.))
        with self.assertRaises(ValueError):
            project([None,None]+[f]*6)
        with self.assertRaises(ValueError):
            project([replace(f,gain=0.)]+[f]*7)
        with self.assertRaises(ValueError):
            project([replace(f,stamps=((math.nan,)*81,)*2)]+[f]*7)

    def test_statistics(self):
        self.assertAlmostEqual(quantile([0,2,4,8],.75),5.)
        self.assertEqual(list(sample_indices(_recorded_words(),23,12)),[20,20,5,12,22,13,19,4,15,16,14,21])
        self.assertAlmostEqual(wilson(9,169)[1],.09809986561407524,places=13)


class FrozenResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load_scores()
        cls.result = evaluate(cls.data)
        cls.replay = audit(cls.result)

    def test_decisions_and_known_recoveries(self):
        counts = {s:(sum(q.values()),len(q))for s,q in self.replay["checks"].items()}
        self.assertEqual(counts,{"sparse":(1,6),"transfer":(21,21),"galaxy":(31,33),
                                 "noise":(31,40),"reference":(13,16)})
        self.assertTrue(all(self.result["known"].values()))
        self.assertEqual(self.replay["reference_counts"],{"stars":11,"repeated":[4,3],"same_stars":3})
        self.assertEqual(self.replay["inventory"]["held_products"],40)

    def test_held_labels_cannot_change_cutoffs(self):
        removed = {t:{k:v for k,v in by.items() if v.field.startswith("V")}
                   for t,by in self.data.items()}
        self.assertEqual(fit(removed)[0],obj("frozen_cuts"))

    def test_recomputations(self):
        report = check_moments(self.data,self.result["cuts"],False)
        self.assertEqual(report["recomputed"]["W"],27149)
        self.assertEqual(report["recomputed"]["J"],101)
        self.assertEqual(report["disagreements"],0)

    def test_tradeoffs(self):
        p = self.result["paired"]
        for key,w,l in (("m5",140,84),("crowd5",159,95),("m8",8,15),("crowd8",14,16)):
            self.assertEqual([p[key+"_W_D"][v] for v in ("wins","losses")],[w,l])
        self.assertAlmostEqual(p["crowd5_W_D"]["block95"][0],.019059417922187936,places=13)
        self.assertEqual(self.result["clean"]["galaxy"]["W"],108)
        self.assertEqual(self.result["clean"]["galaxy"]["D"],51)
        pos = self.result["positions"]["crowd5"]
        self.assertEqual((pos["n"],pos["detected"]["W"],pos["two_nights"]["W"]),(240,191,75))
        self.assertEqual(sum(pos["fit_outcomes"].values()),480)

    def test_descriptive_matching(self):
        m = self.result["retrospective"]
        self.assertEqual(m["clean"]["exact"][METHODS]["negative_counts"],[79,79])
        crowd = m["with_neighbor"]["exact"]
        self.assertTrue(crowd[METHODS]["degenerate"])
        self.assertEqual(crowd[METHODS]["negative_counts"],[0,0])
        self.assertEqual(crowd["DW"]["negative_counts"],[72,77])
        self.assertEqual(crowd["DW"]["positive_and_control_counts"]["crowd5"],{"W":1437,"D":1281})

    def test_stress_reverses_order(self):
        rows = {(x["label"],x["method"]):x for x in read_table("noise_matched")}
        def joint(m):
            return sum(int(rows["union",m][s+"8_pairs"]) for s in ("galaxy","wing","corr"))
        self.assertEqual([joint(m) for m in "WCN"],[1045,15,1512])
        self.assertEqual([int(rows["galaxy",m]["galaxy8_pairs"]) for m in "WN"],[833,698])


if __name__=="__main__":
    unittest.main()
