# Stability constraints and the choice of sections

This analysis holds the available assignments fixed while changing the stability requirements. It also compares two tests of sensitivity to loading and measures how adding section choices changes the attainable mass. The comparisons use the 48 evaluation geometries and the stored structural solutions.

## Reproduce the comparisons

Use Python 3.12 with the standard library and assertions enabled. From the Data and Code directory run

    python -B constraint_comparison/compare_constraints.py NEW_OUTPUT_DIRECTORY

Choose an unused output directory outside the input tree. The script reads the data tree containing the script. To use a different copy of the tree, append `--root PATH_TO_DATA_AND_CODE`.

## Assignments and decisions

An assignment consists of the geometry index and the section identifiers in ascending member group order. A repeated assignment counts once in each pool that contains it. The four search arms a00, a01, a10 and a11 indicate whether the search enforces spatial stability J (first digit) and endpoint stability R (second digit). The fixed pools are as follows.

- **Returns** contains all distinct assignments returned by the four searches, including those that fail the nominal assessment.
- **Paired** contains the groupwise combinations of a10 and a11, including both parents.
- **Expanded** adds the groupwise options from a01 when its complete assignment passes all nine nominal checks.
- **Union** combines Returns and Expanded, retaining the complete returns outside Expanded. It introduces no further groupwise combinations.

The program reconstructs the direct assignments and sums IndependentMass_kg in results/design/group_geometry_and_mass.csv. It reads the paired assignments from results/combinations/section_combinations.csv and the additional choices from extended_choices/assignments.csv. For duplicate assignments, all nine decisions must agree and the masses must differ by less than 0.00001 kg. The program uses the paired mass when available, then the mass from the additional choices, then the sum over the returned groups. It checks membership and masses against extended_choices/inventory.csv.

The nominal force–moment angle is 90 degrees. The interval inputs are results/combinations/returned_decisions.csv and results/combinations/paired_decisions.csv (final bounds) and extended_choices/bounds.csv. An upper bound at or below 1.00000001 establishes a pass. A lower bound above this threshold establishes a violation. The program requires every interval to decide its check. When a violation ended refinement early, other intervals can be wider than those for assignments passing all nine checks. The comparisons with one stability requirement use these threshold decisions.

The seven common checks are Strength, S1Fatigue, Slenderness, DoverT, TransitionDrift, RatedFrequency and ElasticCombinedBeamGuard. J uses Stability and R uses MemberEndStabilityEnvelope. The three selection rules retain the seven common checks and impose J, R or both (JR). Each minimum refers to one geometry and one finite pool. The mass comparisons use unrounded values. Each reported change of assignment compares the ordered section identifiers.

## Rotation and phase tests

These tests start from assignments passing all nine nominal checks. For each prescribed force–moment angle, J and R use the equilibrium solution at that angle. The other seven checks keep their nominal values. The rotation test instead holds the nominal end actions fixed and requires J to pass at unit amplitude for every relative rotation of the interior moment. The lower endpoint of the amplitude bracket passes and the upper endpoint has a strict violation. A lower endpoint of at least one gives a pass at unit amplitude. An upper endpoint of at most one gives a violation there.

Paired inputs come from phase_validation/phase_designs.csv and results/towers/directional_radius.csv. Inputs for additional assignments come from phase_diagnostics/extension/phase_designs.csv and extended_rotation/limits.csv. The keys are the case and the paired Mask or additional Choice. The phase file for additional assignments stores Choice in the Mask column.

| Requirement | Angles in degrees | Rotation at nominal end actions |
| --- | --- | --- |
| Nominal | 90 | No |
| Central | 75, 90, 105 | No |
| Five | 60, 75, 90, 105, 120 | No |
| Rotation | 90 | Yes |
| CentralRotation | 75, 90, 105 | Yes |
| Both | 60, 75, 90, 105, 120 | Yes |

## Output

All masses are in kg. Binary fields use 1 for true and 0 for false. Blank test entries indicate that the assignment did not qualify for that test. Blank minima indicate that no assignment qualified. Lists of cases and arms use spaces. Section identifiers use semicolons.

- **assignments.csv** lists all distinct assignments, their pool identifiers and their pass indicators. MatchingArms identifies direct returns. Mask identifies paired assignments. Choice identifies the assignments evaluated in the extension, including six repeats from the paired set. Zero is a valid index. PassJ and PassR record the two individual decisions before applying the seven common checks.
- **constraint_effects.csv** counts assignments passing the seven common checks and divides them into four mutually exclusive groups according to J and R. J_kg, R_kg and JR_kg sum the respective minima over the same geometries. AddR compares JR with J and AddJ compares JR with R. The percentage increase equals 100 times the increase in summed mass divided by the sum for the starting rule. The changes and cases columns count and identify geometries whose minimizing assignment changes.
- **conditional_minima.csv** gives the mass and sections under each stability rule by geometry and pool. AddR_kg and AddJ_kg give the increases for that geometry.
- **paired_nominal_minima.csv** selects one lightest paired assignment per geometry passing all nine nominal checks. It keeps the same assignment for every test. Pass60 through Pass120 indicate a joint pass of J and R at each angle.
- **paired_cross_counts.csv** cross-classifies rotation and phase outcomes for the fixed nominal choices (Lightest) and all paired assignments passing the nine nominal checks (All). Both counts passes of both tests. RotationOnly and PhasesOnly count passes of exactly one test. Neither counts failures of both. Omit34 excludes every assignment of geometry 34 when equal to 1.
- **selection_savings.csv** selects the lightest qualifying assignment anew under each requirement in Returns and Expanded. A single assignment must satisfy every test in that requirement. NewCases lists geometries covered only by Expanded. The two mass sums and the list of lighter choices use only the common geometries. Saving_pct is 100 times the reduction in their summed mass divided by their summed Returns mass. Share34_pct is the percentage of the total reduction contributed by geometry 34 when that geometry is common and the total reduction is positive. Rows with Omit34 equal to 1 recompute both sums after excluding that geometry.

