import math,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from normal_choice import report, paired, grid_example

class Tests(unittest.TestCase):
    def test_vignette(self):
        v=grid_example()
        self.assertEqual(v['fold']['original'],90)
        self.assertEqual(v['fold']['high'],0)
        self.assertEqual(v['fold']['ties'],1)
        self.assertAlmostEqual(v['single']['original'],45)
        self.assertTrue(v['contrast']['reversal'])
    def test_order_invariance_under_storage(self):
        a=[('p',12,[(12,0),(24,90),(14,60)])]
        self.assertEqual(report(a),report([('p',12,[(24,90),(14,60),(12,0)])]))
        self.assertEqual(report(a)['high'],90)
    def test_bounds_crossed(self):
        b=[('p',5,[(4,30),(5,80)])]
        d=[('p',5,[(4,50),(5,60)])]
        self.assertEqual(paired(b,d,[1],[1])['lo'],-30)
        self.assertEqual(paired(b,d,[1],[1])['hi'],30)
    def test_strict_reversal_of_very_small_differences(self):
        fold = [('p', 0, [(0, 0), (1, 2e-200)])]
        middle = [('p', 0, [(0, 1e-200)])]
        zero = [('p', 0, [(0, 0)])]
        self.assertTrue(paired(fold, middle, [1], [1])['reversal'])
        self.assertTrue(paired(middle, fold, [1], [1])['reversal'])
        self.assertFalse(paired(fold, zero, [1], [1])['reversal'])
    def test_weight_is_not_average(self):
        r=report([('large',1,[(1,0)])]*19+[('small',2,[(2,90)])])
        self.assertEqual(r['original'],0.)
        self.assertEqual(r['equal_patch'],90)
        self.assertEqual(r['mean_p90'],45)
    def test_nearby_candidates_never_invert_the_interval(self):
        rows = [('p', 0, [(0, 1.0000000000000002), (1, 1.0000000000000004)]),
                ('p', 0, [(0, 5.0)])]
        stats = report(rows)
        self.assertLessEqual(stats['lower'], stats['original'])
        self.assertLessEqual(stats['original'], stats['upper'])
        delta = paired(rows, rows, [0, 1], [0, 1])
        self.assertLessEqual(delta['lo'], 0)
        self.assertLessEqual(0, delta['hi'])
    def test_validation(self):
        for bad in ([], [('p',0,[])], [('p',1,[(1,91)])], [('p',0,[(0,math.nan)])],
                    [('p',0,[(0,2),(0,1)])],[('',0,[(0,35)])],[('p',8,[(3,67)])]):
            with self.assertRaises(ValueError):report(bad)
    def test_support(self):
        with self.assertRaises(ValueError):paired([('p',1,[(1,0)])],[('q',1,[(1,1)])],[1],[1])
    def test_ordered_centers(self):
        rows=[('p',1,[(1,v)]) for v in (0,1)]
        for ids in (([0,1],[1,0]),([0,1],[0,2]),([0,1],[0]),([1,1],[1,1]),([],[]),
                    ([1,2],[True,2]),(['',1],['',1]),([None,1],[None,1])):
            with self.assertRaises(ValueError):paired(rows,rows,*ids)
        self.assertEqual(paired(rows,rows,['a','b'],['a','b'])['lo'],0)
    def test_quantile(self):
        self.assertAlmostEqual(report([('p',1,[(1,v)]) for v in range(12)])['original'],9.9)
        self.assertEqual(report([('p',1,[(1,v)]) for v in range(10)])['equal_patch'],8)
    def test_no_weak_tie(self):
        a=[('p',0,[(0,11),(2,70)])]
        self.assertFalse(paired(a,a,['x'],['x'])['reversal'])
if __name__=='__main__':unittest.main()
