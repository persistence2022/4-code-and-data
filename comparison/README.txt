Budgeted section selection with an all-rotation requirement
==========================================================

Scope
-----

This analysis uses the supplied structural responses. Every geometry uses only the sections returned by a10 and a11. A mask bit equal to one selects the a11 section for the corresponding changed group, in increasing group order from the least significant bit. Mask zero selects a10. The all-ones mask selects a11. Identical parents count once.

Place the entire comparison directory under Data and Code. From Data and Code run

    python -B comparison/compare.py
    python -B comparison/test_compare.py

Python 3.12 and its standard library suffice. The scripts also accept --root pointing to Data and Code and --out pointing to an alternative results directory. Pass the same arguments to both scripts. The first script writes three CSV files and replaces files of the same names in the specified output directory. The second reads them and checks the analysis. Leave assertions enabled. These commands are separate from the MATLAB entry point.

Input checks
------------

The following paths are relative to Data and Code.

* results/design/group_geometry_and_mass.csv provides the two parental section lists. Compute group mass from nodal length, annular area and density before requesting feasibility.
* results/combinations/section_combinations.csv supplies the masks and section rows. Cross-check mass within 1e-7 kg and check the common acceptance status. The directional, elastic and endpoint gaps for passes must be at most 1e-5.
* results/combinations/paired_decisions.csv supplies FinalLower, FinalUpper and FinalStatus for all nine checks per assignment. Every pass requires an upper bound at or below 1.00000001. A lower bound above this value proves violation. Reject ambiguous input.
* results/towers/directional_radius.csv supplies a lower bound L that passes and an upper witness U that strictly violates for each assignment passing the nine checks. Accept a positive target t when t <= L and reject it when t >= U. An interior target requires refinement. Target zero denotes the nine original checks alone. All positive targets add the all-rotation spatial check at fixed end actions. They retain the original nine checks.

Query accounting
----------------

The 70 distinct parents have known nine-check decisions. Under common initialization, evaluate the directional limits of all 49 parents that pass the nine checks for each positive target. The comparisons treat each target as a separate problem. After initialization one previously unseen nonparent costs one new nine-check query. If that query passes, it costs one additional directional limit assessment for a positive target. A single limit can serve many amplitudes in practice. Do not sum the costs across targets. Counts measure potential requests to the structural solver and the directional routine. Only the paired selection stage enters these counts.

The exact mass-ordered schedule can defer parental limits. Visit all masks by increasing mass and evaluate a limit only after the nine checks pass. Stop at the first admissible mask. For an empty feasible set, visit every mask. LazyLimits includes both parental and nonparent limits under this schedule. It replaces ParentLimits plus NewLimits. In both schedules the number of new nine-check requests is the same. The replay sorts all available masses because the largest set contains only 128 masks. It reproduces the increasing-mass query sequence for each geometry.

Policies and information
------------------------

The trace generator sees masses, parental decisions and a function returning one Boolean per requested mask. It cannot use recorded limits, constraint magnitudes or the exhaustive optimum to choose a mask. It discards queried masks and all masks at least as heavy as the best admissible choice. The incumbent starts as the lightest admissible parent when one exists.

* mass takes the lightest remaining mask.
* restore tries one-group reversions from a11, lightest first, and stops when none remains.
* descent tries the lightest remaining one-group neighbour of the incumbent. If no parent passes, start with neighbours of either parent. After a success, continue from the improved incumbent. Stop when this neighbourhood is exhausted.
* shells visits masks by increasing minimum Hamming distance to either parent, breaking ties by mass.
* restart follows descent. When it stalls, sample uniformly among the remaining strictly improving candidates, or all remaining candidates if there is no incumbent. A successful sample starts a new descent.
* uniform samples uniformly from the remaining candidates without replacement.

Each trial uses one independent random.Random(1000003 * CaseIndex + trial) stream per geometry. The same seed schedule applies to both randomized policies and every target. Trials are numbered 0 through 255. Budgeted results are prefixes of the same sequential trace, with no access to later responses. Caps apply per geometry. Unused calls are not reassigned. A cap of 128 exceeds every possible number of new queries. A cap of zero gives parent selection.

Outputs
-------

* results/amplitudes.csv gives exact minima counts across 48 geometries. Feasible counts geometries with a solution. WithParent counts those with an admissible parent. Retained counts unchanged nominal minima. NewWinners counts minima obtained by recombination. Admissible counts individual masks. EnumerationChecks excludes parents. EnumerationLimits includes parents.
* results/choices.csv gives each exact choice, its bracket, the best admissible parent, the mass change from the nominal minimum and the ordered nonparent query masks. Empty mask and mass entries mean that no eligible choice exists. A zero is an actual mask. Masses and differences are rounded separately to six decimal places in kg.
* results/budgets.csv gives totals across all geometries by cap, policy and target. NewLimits excludes parent initialization. For randomized policies each total is averaged over trials. SDMinima and SDChecks are population standard deviations over these trial totals, with the set of geometries held fixed. Found counts geometries with an incumbent. MinimaFound counts incumbents that match the exhaustive optimum. CertifiedMinima requires that every lighter mask has been excluded. CertifiedEmpty requires rejection of all masks. A search that stalls without a feasible choice cannot certify emptiness unless it has checked all masks. MissedFeasible gives the number of feasible sets without an incumbent. ExcessOnFound_kg sums excess mass only where an incumbent was found. Interpret it alongside MissedFeasible.

The tests use stored masses and aggregate decisions for an independent exhaustive comparison with the reconstructed responses. They also exercise all 256 Boolean functions on three groups under two mass orderings, including nonmonotone feasibility and local traps.
