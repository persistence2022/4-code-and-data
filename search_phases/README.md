# Load phases after nominal searches with weighted endpoint moments

The comparison applies the same original-axis gradient weighting to every pool. The a01 and a11 searches apply the gradient factor to the endpoint bending term during section selection. The a00 and a10 searches omit the endpoint test and retain their original returns. Every candidate must first satisfy all nine requirements at 90° under gradient weighting. The seven requirements other than spatial and endpoint stability keep their nominal decisions at other phases. A qualifying design uses the same sections at all included angles.

## Reproduction

Start in the Data and Code root and use a fresh output directory for each command. Python 3.12 uses only the standard library. Keep assertions enabled. To obtain the mass and coverage results from the supplied intervals, run this command in a terminal.

    python -B search_phases/compare_search.py --out ../search_comparison

To regenerate the intervals, run the following commands in a single-thread MATLAB R2024b session.

    addpath('search_phases')
    search_phases(pwd,fullfile('..','search_intervals'))

Return to the terminal in the Data and Code root.

    python -B search_phases/compare_search.py --intervals ../search_intervals --out ../search_comparison_new

The MATLAB function reads the frame and load models in project/vendor/computation, the case index in results/design and the assignment and return tables in weighted_search. The optional third argument replaces the weighted_search path. The Python options --root, --search and --phases allow alternative paths to Data and Code, weighted_search and phase_weighting. The Python program compares the nominal intervals with weighted_search/envelopes.csv and joins the original inventory decisions to section vectors from results/combinations and extended_choices.

## Calculations

Both searches use the nominal load phase. The five-phase evaluation holds their returned sections fixed. The frame calculation follows the [phase and weighting analysis](../phase_weighting/README.md). For each prescribed included angle, the spatial interaction J and gradient-weighted endpoint interaction are separately maximized over continuous load direction, member and load row. J also ranges over the member length. The target interval widths are 2 × 10⁻⁸ and 5 × 10⁻⁹, respectively. An upper estimate at or below 1.00000001 gives a pass. A lower estimate above that threshold establishes an exceedance.

The 42 eligible a11 returns and eight eligible a01 returns are each recomputed at five phases. Six assignments coincide across these arms, giving 44 distinct assignments and 220 distinct design–phase pairs in 250 arm-specific records. The original a00 and a10 returns contribute 42 eligible assignments after deduplication. Of these, 39 occur among the 44, leaving 47 distinct designs across the four arms. The program checks all overlapping phase decisions before taking the minimum mass within each geometry.

## Data files

- **phase_intervals.csv** stores 250 records keyed by Case, Arm and Phase_deg. AssignmentID refers to weighted_search/assignments.csv. PeakEulerRatio is the maximum active compression relative to the Euler force. JLower and JUpper bracket the spatial maximum. GradientLower and GradientUpper bracket the weighted endpoint maximum. Each witness has a one-based member and original load-row index and a force direction in degrees. JStation is the normalized coordinate from end I to end J. JointPass equals one if both stability tests pass at the specified phase.
- **minima.csv** lists per-geometry counts and minimum masses for each pool and phase set. AssignmentID identifies a matching return, where available. InventoryID combines the original paired Mask or additional Choice with its source. SectionIDs follows increasing group order. An empty mass denotes no qualifying design. Each geometry and ordered section vector counts once within a pool.
- **comparison.csv** reports qualified designs and covered geometries. Added and Lost give case indices relative to the named reference. Lighter and Heavier compare minima only on common geometries. NetSavingOnCommonCases_kg sums the reference minimum minus the pool minimum over these geometries. Absolute differences up to 0.0001 kg count as ties.

Nominal uses the 90° phase. Three uses 75°, 90° and 105°. Five adds 60° and 120°. OriginalA11 and OriginalDirect use the original searches, with Direct pooling all four arms. WeightedA11 and WeightedDirect use the searches with gradient weighting. CombinedDirect merges the two direct pools. OriginalExpanded uses the 374 original assignments, of which 223 satisfy the weighted nominal requirements. Union merges OriginalExpanded and WeightedDirect. These are unions of complete assignments. The comparison introduces no further group substitutions.
