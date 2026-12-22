"""Direct geometry and aggregation checks on generated inputs only."""
import itertools
import math
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from normal_choice import grid_example, paired, report


class Example(unittest.TestCase):
    def test_standalone(self):
        out = subprocess.check_output(
            [sys.executable, "-IB", ROOT / "examples/fold.py"], text=True
        )
        self.assertEqual(out.strip(), "90 0 45 45")

    def test_shared_projection_and_unsigned_normals(self):
        p, q = (1, -2, -2), (1, 0, 0)
        self.assertEqual(sum((a-b)**2 for a,b in zip(p,q)), 8)
        ends = [(0, 0, 2), (0, 10, 0), (0, 2, 2)]
        centroid_costs = []
        for third, angle in zip(ends, [90, 0, 45], strict=True):
            original = ((0, 0, 0), (2, 0, 0), third)
            for v in original:
                residual = sum((a-b)*(c-b) for a,b,c in zip(p,q,v))
                self.assertLessEqual(residual, 0)
            centroid_costs.append(sum(
                (3*x - sum(t))**2 for x,t in zip(p,zip(*original))
            ))
            for a,b,c in itertools.permutations(original):
                u = [y-x for x,y in zip(a,b)]
                v = [y-x for x,y in zip(a,c)]
                n = [u[i-2]*v[i-1] - v[i-2]*u[i-1] for i in range(3)]
                theta = math.degrees(math.acos(abs(n[2])/math.hypot(*n)))
                self.assertAlmostEqual(theta, angle)
        self.assertLess(centroid_costs[0], centroid_costs[1])
        demo = grid_example()
        self.assertAlmostEqual(demo['contrast']['original'], -45)
        self.assertAlmostEqual(demo['contrast']['high'], 45)

    def test_bounds_cover_every_choice(self):
        votes = [[(0, 12), (1, 62)], [(0, 54), (1, 48)], [(0, 11)]]
        base = [('p', 0, f) for f in votes]
        other = [('p', 0, [(i, 90-t) for i,t in f]) for f in votes]
        bounds = paired(base, other, range(3), range(3))
        def all_scores(rows):
            for selection in itertools.product(*(v for _,_,v in rows)):
                chosen = [('p', i, [(i, theta)]) for i,theta in selection]
                yield report(chosen)['original']
        differences = [y-x for x in all_scores(base) for y in all_scores(other)]
        self.assertAlmostEqual(min(differences), bounds['lo'])
        self.assertAlmostEqual(max(differences), bounds['hi'])

    def test_high_id_is_neither_maximum_nor_minimum_angle(self):
        row = [('p', 0, [(0, 0), (1, 90), (2, 45)])]
        self.assertEqual(report(row)['high'], 45)
        self.assertEqual(report(row)['lower'], 0)
        self.assertEqual(report(row)['upper'], 90)

    def test_exact_inverse_threshold_at_nine_tenths(self):
        rows = [(str(i), 1, [(1, 25 if i < 9 else 90)]) for i in range(10)]
        rows += [rows[0]] * 6
        self.assertEqual(report(rows)['equal_patch'], 25)


if __name__ == "__main__":
    unittest.main()
