# Load phase and endpoint weighting for fixed section assignments

This analysis holds the section inventory fixed across 48 geometries. It compares the unit endpoint factor with the product of two signed end-moment factors. The load phase is the included angle between the applied horizontal force and bending moment. At each prescribed phase, the common load direction varies continuously. A design must pass at every phase in the selected set with the same section assignment. The seven requirements other than spatial and endpoint stability retain their nominal 90° decisions.

## Reproduction

Start in the Data and Code root. Use Python 3.12 with assertions enabled and MATLAB R2024b. The Python program uses the standard library. Each output directory must be new. The examples write outside the data package.

To obtain the decisions and comparisons from the supplied numerical intervals, run the following command in a terminal.

    python -B phase_weighting/compare_phases.py --out ../phase_comparisons

To regenerate the numerical intervals, run the following commands in a single-thread MATLAB session.

    addpath('phase_weighting')
    phase_weighting(pwd,fullfile('..','phase_intervals'))

Then return to the terminal in the Data and Code root.

    python -B phase_weighting/compare_phases.py --inputs ../phase_intervals --out ../phase_comparisons_new

The Python option --root accepts an alternative path to the Data and Code root. The MATLAB function reads the model, load and section data in project/vendor/computation, the geometry index in results/design and the design and phase files listed below. The [endpoint calculation](../endpoint_sensitivity/README.md) defines the local axes, resistance terms and numerical bounds. The [section inventory](../extended_choices/README.md) describes the group choices and assignment identifiers.

## Selection and calculations

The paired inventory contains 340 combinations of a10 and a11 sections. The expanded inventory adds 34 distinct assignments using the additional a01 section choices. The nominal decisions come from results/combinations/paired_decisions.csv and extended_choices/bounds.csv. Of 374 assignments, 163 satisfy all nine requirements with a unit endpoint factor. A further 60 fail only the nominal endpoint check. The remaining 151 violate at least one unchanged requirement. The program matches direct returns by geometry and section list against endpoint_sensitivity/fixed_designs.csv.

J denotes the spatial maximum, R the unit-factor endpoint maximum and G the weighted endpoint maximum in the original local axes. For a signed smaller-to-larger end-moment ratio r and compression-to-Euler ratio ρ, the factor on each transverse axis is 1 − 0.35√ρ (1 − r). The product multiplies the moment term before maximization. When both end components vanish on one axis its factor is one. In the admissible Euler domain the product lies between zero and one, so R bounds G for all transverse reference axes.

The decision threshold is 1.00000001 throughout. An upper estimate at or below the threshold establishes a pass. A lower estimate above it establishes an exceedance. The MATLAB calculation uses binary64 arithmetic with a buffer of 10⁻¹¹ and targets interval widths below 2 × 10⁻⁸ for J and 5 × 10⁻⁹ for endpoint quantities.

- The two phase_designs.csv files in phase_validation and phase_diagnostics/extension contain 815 records for the original 163 assignments. A spatial failure fixes the joint decision for all axes. Joint acceptance with a unit factor also fixes it. Only the 47 records passing J and exceeding R require another endpoint calculation. Their recalculated J and R intervals overlap the corresponding archived intervals.
- The other 60 assignments comprise 59 paired combinations and one additional assignment. The program recomputes their five phases, yielding 300 records. All 60 pass at 90° with the original-axis weighting.
- Across 1,115 design–phase pairs, 348 fail J, 622 pass both J and R, and 145 pass J but exceed R. For 139 of the last 145, the common upper bound establishes acceptance at every transverse reference rotation. For the other six, all at 90° in case 24, the original axes give a pass and a rotation of +5° gives an exceedance. Thus 767 pairs pass in the original axes and 761 pass for every axis choice.

The rotation calculation keeps equilibrium, end releases and physical moment vectors fixed. An angle ω replaces the components by M₂ cos ω + M₃ sin ω and −M₂ sin ω + M₃ cos ω. A quarter turn exchanges the axes and reverses the sign on one of them, preserving the factor product. The sampled rotations run from 0° through 87.5° in 2.5° increments. Acceptance for all rotations follows from the upper bounds. A single exceedance establishes dependence on the reference axes for a design passing in the original axes.

## Numerical files from MATLAB

- **phase_transitions.csv** contains the 47 recalculated records. **nominal_extension.csv** contains the 300 records for the other 60 assignments. Case is the geometry index. Mask identifies a paired design unless Additional is one, in which case it is the Choice in extended_choices/assignments.csv. Phase is in degrees and Mass is in kg. JL and JU bracket J, RL and RU bracket R, and GL and GU bracket G. Member, Load and Beta give the one-based member and original load-row indices and factor product at a witness for G. AL and AU bracket the maximum of the common upper expression over load direction, member and load row. Only AU establishes an upper bound on G for arbitrary axes.
- **axis_projections.csv** gives 36 rotations for each of the six remaining designs. AxisRotation_deg is the reference rotation. Lower and Upper bracket the weighted endpoint maximum. Member, LoadRow, ForceDirection_deg and BetaAtWitness identify a witness for the lower estimate. CompressionRatio, MomentRatio and EulerRatio are normalized end compression, normalized end moment and compression divided by the Euler force. MI2, MJ2, MI3 and MJ3 give the signed normalized end components in the rotated axes. EndRatio2 and EndRatio3 are the corresponding signed ratios. GradientPass is one for a pass and zero for an exceedance. Tied maxima can yield different witness locations.

## Comparison files from Python

- **decisions.csv** contains all 1,115 decisions. The key is Case, Source, ID and Phase. ID is the paired Mask or the additional Choice. NominalUnitEligible indicates eligibility at 90° with unit weighting. UnitJoint and WeightedJoint refer to joint spatial and endpoint acceptance at the indicated phase. WeightedJoint uses the original axes. AllAxesSufficientPass records joint acceptance from the uniform bounds, and SpatialPass records acceptance of J alone. Arms lists the matching search returns. Mass_kg gives the design mass.
- **phase_counts.csv** partitions each population by phase. SpatialOnlyUnderUnit counts J passes with R exceedances. ResolvedByUpperBound counts the subset accepted by the common upper bound. AxisDependent counts the remaining cases with opposite decisions at 0° and +5°. WeightedJointPass uses the original axes. AllAxesJointPass counts passes for all transverse reference axes.
- **summary.csv** compares five rules. Unit and Weighted163 use the same 163 nominally eligible assignments. Weighted223 applies the weighted nominal screen to the full inventory. PassForAllAxesBound223 uses the uniform bounds. The six counterexamples show that this sufficient test identifies the full set passing for all axes in these data. Spatial223 retains only J in the stability comparison. Nominal uses 90°, Three uses 75°, 90° and 105°, and Five adds 60° and 120°. The pools are the a11 returns, distinct direct returns from all four searches, the paired inventory and the expanded inventory. The paired pool can omit a direct a01 return. QualifiedDesigns counts assignments and CoveredGeometries counts geometries with at least one qualifying assignment. Case34 fields give the qualifying count, minimum-mass design ID and mass in tonnes. NewVsDirect and LighterVsDirect list geometries newly covered or lighter than the direct minimum. NetSavingOnCommonCases_kg sums the direct minimum minus the pool minimum on common geometries, treating absolute differences up to 0.0001 kg as ties. The comparison fields apply to Paired and Expanded.
- **axis_comparison.csv** applies the same rotation to all members for each angle and repeats the comparison by phase set and pool. The Case24 fields identify the qualifying count and minimum-mass assignment in case 24. A blank minimum denotes an empty qualifying set.
