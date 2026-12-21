# Section selection under common stability requirements

The comparison uses 48 evaluation geometries. For each geometry, candidate pool and requirement, it selects the lightest qualifying assignment. The same assignment must pass every test in that requirement. Counts of assignments and counts of geometries with at least one qualifying assignment are reported separately.

## Run

Use Python 3.12 with the standard library and assertions enabled. From the Data and Code directory run

    python -B selection_comparison/compare_designs.py NEW_OUTPUT_DIRECTORY

Replace NEW_OUTPUT_DIRECTORY with an unused directory path outside the data tree. The script uses the data tree containing the script unless you specify another directory with --root. It reads existing structural solutions, checks the reported decisions against the numerical intervals and writes five CSV files.

## Candidate pools

- A11 uses the result of the search enforcing both stability constraints.
- Returns uses the distinct results of the four searches a00, a01, a10 and a11. If two searches return the same sections in all groups for one geometry, this design counts once.
- Paired allows every group to use its section from either a10 or a11. There are 340 combinations, including the parents.
- Expanded also allows sections from a01 when its complete design passes all nine nominal checks. There are 374 combinations. These include all nominally eligible returns. The one acceptable a00 design coincides with both parents.

Returns and Paired can each contain choices absent from the other. Expanded includes the nominally eligible choices from both. The comparisons measure the effects of the available sections under fixed acceptance rules. The searches that supply those sections incur the costs listed in extended_choices/search_cost.csv.

## Input and tests

The program joins the assignments in results/combinations/section_combinations.csv and the additional rows of extended_choices/assignments.csv to extended_choices/inventory.csv by case number and ordered section identifiers. It checks all nine interval decisions using results/combinations/paired_decisions.csv, results/combinations/returned_decisions.csv and extended_choices/bounds.csv. The final bounds include the refined strength decisions. The nominal threshold is 1.00000001. The mass matching tolerance across tables is 0.00001 kg. Selection uses the stored masses before rounding for presentation.

Every comparison starts with designs meeting all nine requirements at the nominal force–moment angle of 90 degrees. A phase test applies the two stability limits to the equilibrated actions at that phase. The other seven requirements retain their nominal values. A rotation test uses the end actions at the nominal phase and requires spatial stability for every rotation of the interior moment at unit amplitude. In a combined requirement the rotation test uses the nominal end actions once. Each prescribed phase has its own equilibrium solution.

| Requirement | Force–moment angles in degrees | Rotation test |
| --- | --- | --- |
| Nominal | 90 | No |
| Central | 75, 90, 105 | No |
| Five | 60, 75, 90, 105, 120 | No |
| Rotation | 90 | Yes |
| CentralRotation | 75, 90, 105 | Yes |
| Both | 60, 75, 90, 105, 120 | Yes |

The paired phase and rotation inputs are phase_validation/phase_designs.csv and results/towers/directional_radius.csv. The corresponding inputs for the additional choices are phase_diagnostics/extension/phase_designs.csv and extended_rotation/limits.csv. The keys are case number, source and index. For source paired the index is Mask. For source additional the index is Choice, also stored as Mask in the phase table. Phase decisions use upper bounds at or below the threshold for a pass and a lower bound above the threshold for a violation. For the rotation limit the lower endpoint is admissible and the upper endpoint has a strict witness of exceedance. A lower endpoint of at least one passes and an upper endpoint of at most one fails.

## Output

**coverage.csv** gives the number of qualifying assignments, the number of geometries with a qualifying assignment and the number of those geometries whose lightest choice differs from their nominal minimum in the same pool. NewCases lists geometries covered by Expanded and absent from Returns under that requirement. LighterCases lists geometries where Expanded reduces the minimum mass relative to Returns. Saving_kg sums the reductions over all geometries covered by both pools. Saving_pct divides this sum by the sum of the Returns minima for those same geometries and multiplies by 100.

**minima.csv** gives one row per requirement and geometry. Each pool supplies a minimum mass in kg and the source and index of its assignment. Missing mass and identifier fields indicate that the pool has no qualifying assignment. ExpandedSections lists section identifiers in group order. Saving_kg is the Returns minimum minus the Expanded minimum when both exist.

**case34.csv** gives the two nominal minima from Returns and Paired and the Paired minimum for the three central phases. Each selected design appears at all five phases. J and R denote the spatial and endpoint envelopes. Their lower and upper bounds are accompanied by the member and load row giving the respective lower-bound witness. JointStatus applies to both stability checks at the listed phase. NominalRotationLower and NominalRotationUpper give the limits of the amplitude bracket at fixed nominal end actions, repeated for each phase of the same design.

**case34_groups.csv** partitions the 128 paired assignments in case 34 by the source sections in groups 2, 3 and 5. A zero denotes a10 and a one denotes a11. Each row contains all sixteen choices in groups 4, 6, 7 and 8. NominalRFail and FatigueFail count violations among all sixteen and can overlap. The phase checks use the nominal passes in the same row. All of those pass both stability checks at 75 degrees. The J105Fail and R105Fail columns count failures at 105 degrees. The two R105 bound columns give the smallest lower and largest upper estimate in the row and are empty if no design passes the nominal tests. CentralPass and CentralRotationPass use the rules above.

**case34_contrasts.csv** matches each of the sixteen choices in groups 4, 6, 7 and 8 before and after a single change from a10 to a11. Group 2 stays at a11. The first comparison changes group 3 while group 5 uses a10. The second changes group 5 while group 3 uses a11. The mask bits from least to most significant correspond to groups 2 through 8. NominalBefore and NominalAfter equal one for a pass. Differences are after minus before. Damage uses the nominal tower fatigue intervals at the 0.1 degree resolution in results/combinations/fatigue_resolution.csv. R105 is the endpoint envelope at 105 degrees. Its differences are available only for pairs with two nominal passes. Each lower difference uses the lower estimate after the change minus the upper estimate before it. The upper difference reverses these endpoint choices.
