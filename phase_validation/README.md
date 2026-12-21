# Equilibrated load-phase sensitivity

## Scope and reproduction

The supplied MATLAB function recomputes two stability envelopes at fixed section assignments. It reassembles the frame from the original model data. Run from this folder in MATLAB R2024b.

~~~matlab
dest = tempname;
phase_check(fileparts(pwd),dest)
disp(dest)
~~~

A fresh run writes four CSV files.

- **phase_envelopes.csv** gives one row for each of 48 geometries, two search roles and five relative load angles. J and R are the all-member spatial and endpoint interaction maxima. Stations run from 0 at I to 1 at J. Both angle columns labelled J_angle_deg and R_angle_deg report the horizontal force direction in degrees. Member and row identifiers refer to one sampled witness for each lower estimate. Symmetries and near ties can make these identifiers nonunique.
- **phase_counts.csv** reports results by angle for all 48 pairs and the ten pairs selected by the nominal nine-check gain. A joint pass requires both J and R at or below 1.00000001. 
- **phase_check_nominal.csv** compares 96 role-specific reconstructions at 90 degrees against project/results/structure/common9/fresh_nine_constraints.csv. Some stored intervals are wide because a violation can terminate a check early. IntervalSeparation is zero for overlapping intervals, whereas MaxCorrespondingEndpointDiff also reflects the width of those stored intervals.
- **phase_check_gain10.csv** compares the 20 returns in the nominal gain subset against the more tightly bounded J and R values in results/design/gain_controller_pairs.csv.

The input geometries, releases, loads, material properties and catalogue entries come from the study models listed in project/vendor/computation/config/prepared_models.json. Only the eight evaluation templates enter this calculation. The two fixed assignments per geometry are read from results/design/group_geometry_and_mass.csv and identified with results/design/paired_a10_a11_all48.csv. The nominal curve-b interpolation table is gb50017_table_D_ab.csv in the supplied structural design code. No external toolbox or original MATLAB function is required.

## Methods

Let the horizontal force be F(cos θ, sin θ) and the horizontal bending moment M(−sin(θ+δ), cos(θ+δ)). The included angle is 90°+δ. Within each scenario δ is fixed for every load row and the common direction θ spans the full circle. Taking δ equal to −30°, −15°, 0°, 15° and 30° changes the relative orientation of the applied loads while preserving their magnitudes. The vertical force, torsional moment and factored self-weight are unchanged. These deterministic offsets act on the external loads. The separate sector analysis rotates the quadratic moment at fixed end actions.

An independent linear elastic frame calculation recovers both end actions for each member. The implementation integrates the curvature products of cubic Hermite shape functions and the work of uniform gravity by two-point Gauss quadrature. It eliminates released degrees of freedom locally, imposes a fixed base and a rigid offset at the transition, and solves seven right-hand sides per assignment. The first represents gravity, and the other six represent individual force and moment components at the master node. Linearity allows each angular harmonic to be reconstructed by combining these equilibrated solutions. The method therefore updates the axial and bending actions together. Annular areas and moments of inertia are recomputed from the tube diameters and thicknesses. Equation (3) is evaluated with the same strength factors, column curve and effective lengths as in the nominal analysis.

The search covers every member, all 14 distinct load rows and the full circle in θ. It also covers the entire span for J. Each of the original 16 load rows is represented because rows 5 and 13 duplicate rows 3 and 9. Identical assignments returned in both arms are retained as paired roles.

## Numerical envelope check

For a field, write the normalized compression as p, the normalized biaxial moment as a vector v and its norm as m. Let A be the effective axial resistance, B the bending resistance and k = 0.88 A / N_E. The interaction is f = p + m/(1 − kp). Signed compression is divided by A before clipping at zero and moments are divided by B. The exact maximum n of p over the domain follows from the two end harmonics because axial force is affine along the member. The program rejects a field if its maximum compression reaches the Euler force.

On an angular interval of width w radians and a station interval of width h, let T be the largest corner interaction. Use the following fieldwise constants.

- a is the maximum of the two end axial harmonic amplitudes.
- b is the maximum of the Frobenius norms of the two end moment harmonic matrices.
- d bounds the absolute difference between the normalized end axial forces. It is the absolute constant difference plus the amplitude of the harmonic difference.
- q is the norm of the normalized coefficient multiplying s(1−s) in the spatial moment.

The bilinear interpolant of the four corner compression values, denoted by p_bar, satisfies p ≤ p_bar + a w²/8 by the linear interpolation remainder and convexity of clipping. For the moment norm, m ≤ m_bar + b w²/8 + q h²/4 by the same angular remainder, the quadratic station error and the triangle inequality. Here m_bar interpolates corner norms. For R these inequalities apply separately to the two end maxima at each angle, with h = 0. Clipping and taking endwise maxima preserve the required Lipschitz bound, so the corner range of p is at most a w + d h.

At each corner the residual m + (1 + kT)p − kp² − T is nonpositive. Passing to corner averages adds at most k(a w + d h)²/4 by the variance bound for a bounded scalar. The residual at fixed m increases up to p_bar because p_bar ≤ T and k p_bar < 1. Any excess of p over p_bar contributes at most (1 + kT) a w²/8. Thus the cell maximum is no greater in real arithmetic than

    T + [b w²/8 + q h²/4 + (1 + kT) a w²/8 + k(a w + d h)²/4] / (1 − kn).

A preliminary bound from the maximum axial force and the triangle inequality discards fields below an existing point value. The remaining fields start with 16 angular intervals and the whole member. At each step the code discards cells below the current best point and bisects each retained cell in the coordinate with the larger separate error contribution. The stopping width is 2 × 10⁻⁸ in interaction units, including a numerical buffer of 10⁻¹¹ on each reported endpoint. These are binary64 numerical estimates of real-arithmetic bounds. The estimates condition on the computed frame response and use round-to-nearest arithmetic.

## Minimum mass under joint phase requirements

Table 6 compares stability after re-equilibration with rotation at fixed end actions. The sizing variables are the discrete assignments in results/combinations/section_combinations.csv. The nominal status selects the 152 assignments satisfying all nine requirements at 90°. The two stability checks are evaluated at each additional phase. The seven other constraints retain their nominal values.

From the Data and Code directory, choose a new output folder and run the following commands in MATLAB.

    addpath('phase_validation')
    phase_designs(pwd,'E:/example/phase_selection')

In a terminal at the same data root, pass the same output folder to the Python selector.

    python phase_validation/phase_selection.py . E:/example/phase_selection

The MATLAB calculation rebuilds each assignment from SectionIDs, solves the seven basis loads and recovers the two envelopes at each of the five phases. The columns of phase_designs.csv follow phase_envelopes.csv with Mask replacing Arm and the additional Mass_kg column. Case and Mask identify an assignment. The 760 rows contain 1,344,490 member and load occurrences. The interpolation bounds for the two maxima have a target width of 2 × 10⁻⁸. Each JointStatus uses the larger maximum and a threshold of 1.00000001.

The selector joins these results to results/towers/directional_radius.csv by case and mask. The unit-amplitude test requires a lower radius bound of at least one at fixed nominal end actions. The central three phases are 75°, 90° and 105°. The full set also includes 60° and 120°. An assignment must meet both stability requirements at every phase of the specified set. Each set consists of discrete phases. The horizontal force direction spans the full circle at each phase.

In phase_totals.csv, nominal, central_three, five_phases, all_rotations and both_tests give the paired results for five requirements in Tables 6 and S24. The three central phases combined with rotation are evaluated in selection_comparison. The entries named by angle give the single-phase counts among nominally feasible assignments. The four disjoint assignment sets both_tests, rotations_only, phases_only and neither compare the full rotation and five-phase conditions. In phase_selection.csv the lowest-mass qualifying assignment for each geometry is identified by Mask. NominalMask identifies its lightest nominally feasible assignment. Added_kg is the difference in kilograms. ChangedMinima counts geometries with at least one qualifying assignment for which the selected mask differs from NominalMask.
