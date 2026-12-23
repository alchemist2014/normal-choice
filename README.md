# Normal choice at tied nearest faces

Two mesh fits can swap places in an angular error ranking even when every closest point stays fixed. A point on a shared edge belongs to both triangles. Which triangle supplies the normal?

This small Python example makes the choice visible. The scorer measures how much the 90th percentile of unsigned angular error can change when several faces tie for minimum distance. It takes precomputed candidate lists and runs with **Python 3.10 or newer** using only the standard library.

## See the reversal

Run from the repository root.

```sh
python3 -IB examples/fold.py
python3 -IB src/normal_choice.py
python3 -IB -m unittest discover -s tests -v
```

The first command prints `90 0 45 45`. The second shows the two reports and their paired difference as JSON. Lower angular error wins.

| Tie rule | Fold | Single triangle | Single minus fold | Lower error |
|---|---:|---:|---:|---|
| Start with the nearer centroid | 90° | 45° | −45° | Single triangle |
| Pick the greatest tied face ID | 0° | 45° | +45° | Fold |

The query is **p = (1, −2, −2)**. All three triangles have vertices (0, 0, 0), (2, 0, 0) and (0, y, z). For the fold the last vertex is (0, 0, 2) on face 0 and (0, 10, 0) on face 1. For the single triangle it is (0, 2, 2).

Each triangle has the same unique nearest point **q = (1, 0, 0)** at squared distance 8. For each vertex v, the dot product (p − q) · (v − q) is nonpositive. By convexity this holds everywhere on the triangle. Expanding the squared distance shows that every other point is farther away. The unsigned angle to the z axis uses the absolute dot product with the unit face normal, which gives the three angles in the table.

## Compare your own scores

For a short interactive example, start Python in the repository root and run the following.

```python
import sys
sys.path.insert(0, "src")
from normal_choice import paired, report

fold = [("crease", 0, [(0, 90), (1, 0)])]
single = [("crease", 0, [(0, 45)])]
print(report(fold))
delta = paired(fold, single, [7], [7])
assert (delta["original"], delta["high"]) == (-45, 45)
assert delta["reversal"]
```

Supply one row per query, in the form `(patch_name, selected_face_id, candidates)`. List **all** minimizing faces as distinct `(face_id, unsigned_angle_degrees)` pairs, including the selected face. Use nonnegative integer face IDs and angles from 0° to 90°. A singleton represents a unique minimizing face.

Pass a separate, ordered list of center IDs for each fit. Use a nonempty string or an integer for each ID. The pair of patch name and center ID must identify one site. The scorer checks that the two ordered lists of sites match. You remain responsible for geometric alignment and for finding every tied face.

| Field | Meaning in a single report |
|---|---|
| `original`, `low`, `high` | Linearly interpolated pooled 90th percentile using the selected, lowest-ID or highest-ID tied face |
| `lower`, `upper` | Pooled 90th percentile using the smallest or largest angle available at each query |
| `equal_patch` | First angle where the equally weighted mixture of patch distributions reaches 90%, using exact integer mass comparisons |
| `mean_p90` | Arithmetic mean of the per-patch interpolated 90th percentiles |
| `centers`, `ties`, `changed`, `spread_gt_1` | Counts of queries, ties, changes from the selected face to the highest ID, and angle ranges over 1° |

Both patch summaries use the original selected faces. To evaluate a different rule, replace the selected IDs and keep the candidate sets and query support fixed.

For a sample of size n, the pooled percentile uses zero-based position 9(n − 1)/10 in sorted order. Interpolation uses an exact fraction of the two bracketing floating-point values and rounds once. This preserves ordering even when the endpoints are nearly equal.

`paired` returns **second minus first** for each scoring rule. The flag `reversal` reports a strict sign change between the original and highest-ID differences. The interval runs from `lo = second.lower − first.upper` to `hi = second.upper − first.lower`. If the interval excludes zero, that ordering survives all supplied choices.

## Limits

The bounds permit different decisions at different queries, even if they would require inconsistent face priorities. A single fixed face ordering may give a narrower range. The endpoints use the target angles and are sensitivity diagnostics. They carry no probability interpretation.

The example is synthetic. The code does not search a mesh, certify floating-point ties, or measure how often reversals occur in applications.

## Credit

See [contributions and AI assistance](CONTRIBUTORS.md), [software citation](CITATION.cff) and the [MIT license](LICENSE).

---
Research directed by Jamar Johnson, independent researcher. ORCID: https://orcid.org/0009-0006-2122-6991 · Research website: https://alchemist2014.github.io/ · Google Scholar: https://scholar.google.com/citations?user=DAL8p6wAAAAJ
