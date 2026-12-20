# Bounded rotations of the quadratic moment

This experiment tests a symmetric sector of **relative** rotations at unit amplitude. It holds the axial field, end moments, resistances and amplification fixed. The load direction still ranges over a full circle and the station over the entire member. Each sector defines a deterministic sensitivity test for a member field.

## Reproduction

Keep this directory under the unpacked `Data and Code` directory, alongside `mechanics`, `project` and `results`. Run the following command from the directory containing this file.

```sh
python bounded_rotations.py
```

The only third-party dependency is NumPy. The calculation uses CPython 3.12.16 and NumPy 2.3.5. Leave Python assertions enabled. For a separate working copy, use `--base "/path/to/Data and Code"`. The default output is `recomputed/`. Select another directory with `--out`. The switch `--limits-only` recalculates the onset brackets without replaying the other fields. The complete run terminates with an error if a required certificate remains unresolved. Compare classifications and brackets across systems. Floating-point proposals may select different valid witnesses.

The script reads `project/input/fields_unique.json` and the JSON files in `project/input/gain_control_fields/`. It uses `classification.csv`, `all_angles.csv`, `envelopes.csv` and `robust_windows.csv` under `results/rotations/` to identify candidate fields and supply bracket and witness coordinates. It imports the integer field, Bernstein, fixed-point, rotation-arc and alignment routines from `mechanics/`. The full run verifies the candidate lists against the input coefficients, as detailed below.

## Events

Write J(phi) for the spatial maximum and R for the mixed-end maximum, both at their original amplification. For a half-width beta, the closed sector contains rotations from -beta to beta about the stored orientation.

* A switch requires one rotation with J greater than R + 0.000001 and another with J below R - 0.000001.
* A baseline violation means max(J(0), R) exceeds 1.00000001. A new violation requires a baseline pass and an exceedance at some rotation in the sector.
* The intersection of these two events counts fields. Different rotations may witness the two events. Each field may have its own witnesses.

A general field is one load row of one selected member in a returned design. The 280 general fields from the ten geometries that gained feasibility form a subset of the 1,344 general fields. The 29 control fields come from a separate selection of governing members and loads in the paired returns. The selections share one physical field. Counts are reported separately for each selection.

## Sector certificates

Let z = (cos phi, sin phi), let D rotate a vector by 90 degrees and define H(z) as the maximum over stations and load directions of F(P, a + [v,Dv]z). The moment is affine in z. Each local interaction is convex because its moment multiplier is positive. Maximization preserves convexity. Thus an upper bound on H at the three vertices of a triangle is valid throughout that triangle.

Each subarc is at most a quarter circle. For unit endpoints p and q, the tangent intersection is (p+q)/(1+p dot q). The triangle joining these three points contains the arc. After rotating the coordinate system to the angular bisector, the chord bounds the arc from one side and the two supporting tangents bound it from the other. For rational endpoints all three vertices are rational. The tangent vertex may have norm above one. It supplies an upper bound and is never used to assert the existence of a physical rotation.

* To exclude J above a threshold, the program verifies a guarded Bernstein upper bound over the complete member domain at each triangle vertex. A strict exceedance requires an actual point on the unit arc and an exact sign test at its station and action direction.
* To exclude J below a threshold, a single action point must exceed that threshold throughout each subarc. Its location can change between subarcs. Substituting the rotation chart gives a quadratic whose endpoints and any interior minimum are checked exactly. Existence of a rotation below the threshold requires a complete fixed-angle upper bound.
* Unresolved arcs are bisected. The maximum depth is 28. Equality or an insufficiently tight enclosure can prevent resolution. An unsuccessful upper-bound test alone never decides an event.
* Both angular coordinates use (cos,sin) = sign times (1-t^2,2t)/(1+t^2). For sector endpoints the script brackets tan(beta/2) in steps of 2^-34 for beta up to 90 degrees and uses the complementary angle on the opposite chart beyond 90 degrees. Machin's identity and alternating rational bounds for arctangent, sine and cosine enclose these values. Exclusions cover a superset of the sector. Witnesses belong to a subset.
* Binary64 coefficients are interpreted as exact dyadic inputs and amplification uses 22/(25 NE). Floating-point searches only propose action points. Integer inequalities certify their signs. A lower bracket for R is strict and the upper bracket inclusive. The script rounds a lower threshold down and an upper threshold up to multiples of 2^-34. Testing an upper bound against the former and strict exceedance against the latter preserves the required inequalities.

For each field the full run rechecks upper and strict lower bounds for R and J(0), together with a lower witness for the matched endpoints. The endpoint floor excludes switches when R minus this floor is no greater than the separation. In every other field the original orientation already satisfies one strict ordering. The program then certifies the other ordering or rules it out. For every baseline pass, it also rechecks the full-circle threshold by the aligned-moment test. The sector tests use nested half-widths and therefore require only the last negative and first positive decisions on each list.

## Output tables

* `results/sectors.csv` contains cumulative counts at nine half-widths in degrees. Counts of geometries use distinct case numbers within the stated selection.
* `results/onset.csv` and `results/control_onset.csv` give the last passing and first exceeding half-widths on a 0.01-degree grid for the general and control fields. All smaller sectors pass. The infimum half-width for strict exceedance belongs to the interval with its left endpoint included and its right endpoint excluded, by continuity.
* `results/switching.csv` gives the adjacent tested half-widths bracketing each switch. If the original ordering is R, a point witnesses the opposite ordering. If the original ordering is J, the rotation is certified by an upper bound over the entire member domain and the point columns are empty.
* `results/replay.csv` records the ordering check and baseline and additional violations by field. The final column is populated only for additional violations without a switch. A one certifies J greater than R + 0.000001 throughout the circle.

For each witness, use RotationChart as the sign and HalfTangent as the rational chart coordinate. For a point witness, divide ActionNumerator and StationNumerator by 2^38. Apply ActionChart to the resulting angular chart coordinate and use the station fraction directly.
