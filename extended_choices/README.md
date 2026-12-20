# Nominal sizing with additional section choices

## Design sets

The four catalogue searches use the same geometry, load phase of 90 degrees and seven common requirements. The two digits in a00, a01, a10 and a11 indicate enforcement of spatial stability and endpoint stability, respectively. The comparison evaluates every returned assignment against all nine nominal constraints. It uses the 48 evaluation geometries.

The paired set takes the union of a10 and a11 sections separately in each member group. The expanded set adds each section of a01 if the complete a01 assignment passes all nine requirements. Repeated sections within a group count once. The only feasible a00 return coincides with the other returns in case 37. The expanded set therefore includes every feasible return from the four searches. Candidate masses use the annular areas, nodal lengths and steel density represented in results/design/group_geometry_and_mass.csv.

Only cases 10, 25 and 36 gain choices. The structural calculation rebuilds all 40 combinations in these three cases. Six also occur in the paired sets. Across the 48 geometries the expansion adds 34 assignments to the original 340. Each minimum refers to the indicated finite set. The mass comparisons use all four existing search returns. The two-parent query budgets elsewhere in the study omit the cost of the other two searches.

## Reproduction

Run the commands below from the Data and Code directory. Use MATLAB R2024b and Python 3.12 with assertions enabled. The Python comparison uses the standard library. Choose unused output paths outside the repository in place of the example directories.

To compare the supplied results, run this command in a terminal.

    python extended_choices/compare_choices.py --out ../choice_comparison

To recompute the structural response in MATLAB, run the following commands.

    addpath('extended_choices')
    solve_extended(fullfile('..','choice_analysis'))

The MATLAB function uses one computational thread and the model, load, fatigue and frequency inputs in project. It reconstructs the candidate sections from the returned design identities, checks eligibility against reassessment/decisions.csv and solves each assignment with the shared design protocol. A pass requires all nine upper bounds at or below 1.00000001 and gaps at most 0.00001 for the directional, elastic and endpoint checks. A lower bound above the threshold establishes a violation. The solver can stop refinement after establishing a violation.

To generate the comparison from this new analysis, return to the terminal in Data and Code.

    python extended_choices/compare_choices.py --fresh ../choice_analysis --out ../choice_comparison_new

The comparison uses the final constraint intervals in results/combinations/returned_decisions.csv and paired_decisions.csv together with the assignment identities in results/combinations/section_combinations.csv. It checks Cartesian coverage, agreement of the repeated nominal decisions and reconstructed masses to an absolute tolerance of 0.00001 kg.

## Data dictionary

- assignments.csv contains the 40 structural analyses. CaseIndex identifies the geometry. Choice is a zero-based mixed-radix index within the expanded set. Order the groups by increasing identifier and collect unique section identifiers in a10, a11, a01 order. The first group varies fastest. The original paired Mask uses a separate numbering system. Match records across sets by CaseIndex and SectionIDs. InPair and IsA01 indicate membership in the paired set and equality with the a01 return. The three gap columns report directional, elastic and endpoint convergence.
- bounds.csv gives nine rows per CaseIndex and Choice, with the normalized lower bound, upper bound and decision for each constraint.
- comparison.csv compares the lightest feasible search return, the paired minimum and the expanded minimum for each geometry. The three differences are the first named mass minus the second in kg. LightestArms includes ties. LargestUpperConstraint and LargestUpper identify the largest upper bound for the expanded minimum. Empty mass fields indicate that no candidate in the set passed.
- inventory.csv lists the 374 distinct assignments by geometry and increasing mass. MatchingArms lists every search that returned the identical assignment. PassNine is one for an assignment satisfying all nominal requirements and zero otherwise. The expanded set contains 163 nominal passes, including 11 additional assignments selected by InPair = 0 and PassNine = 1.
- search_cost.csv sums SearchCalls and CommonFreshCalls from project/vendor/computation/data/derived/response_tables/S4/all_searches.csv over the 48 geometries in the test partition. PassNine uses the common final assessment. Three additional assignments match a01 returns. The other 31 are new combinations. The 40 structural evaluations include the six original paired choices in the three affected geometries.
