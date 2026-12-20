Analytical screening for the all-member amplitude limit
========================================================

Purpose and sample
------------------

The two calculations bound the largest multiplier of the interior moment for which every member satisfies spatial stability over every load direction, station and relative rotation at fixed end actions. They use the same threshold of 1.00000001, amplification product of 22/25, upper trial amplitude of 3 and dyadic spacing of 2^(-30).

The full set of paired choices supplies 152 nominally feasible assignments. The timing sample takes the minimum-mass assignment in each of the 42 geometries that contain at least one such assignment. The 81,424 fields in this sample represent each member under 14 distinct load rows. Each run starts from equilibrated fields for the same fixed sections.

Reproduction
------------

Use the repository root as the working directory. In MATLAB R2024b run the following commands.

    addpath(fullfile(pwd,'screening_benchmark'))
    fields = prepare_fields(pwd,tempname);
    disp(fields)

This builds the member fields for all 152 feasible assignments. In a terminal at the repository root, replace FIELD_DIRECTORY with the absolute directory printed by MATLAB. Choose two output filenames that do not yet exist.

    python -B screening_benchmark/benchmark.py --fields "FIELD_DIRECTORY" --output times.csv --repeats 3 --processors 0 2 4 6 8 10 12 14
    python -B screening_benchmark/summarize_screening.py times.csv summary.csv

The measurements used Windows 11, an Intel Core i9-14900KF, Python 3.12.16 and NumPy 2.3.5. The measurements span two sessions under identical settings, with 31 designs in the first and 11 in the second (cases 4, 14, 24, 34, 35, 44, 45, 47, 54, 57 and 58). Each design has all six observations in one session. Eight workers were assigned one logical processor each from the list above. Each worker ran both modes for every design assigned to it. Omit the processor list to use one worker without processor affinity, or pass a list of available logical processors on the local system. Processor placement and background activity can affect the timings.

Calculation
-----------

The reference file results/towers/directional_radius.csv identifies the 42 minima, their controlling members and load rows, and their amplitude brackets. The calculations use the integer tests in mechanics/tower_radius.py. With screening enabled, the analytical lower bound in Eq. (21) of the article and Eq. (S30) of the supplement removes fields that satisfy the trial amplitude. A field can also be skipped when the upper trial falls during the search. A nonnegative lower bound initializes bisection for a field that violates the current trial. With screening disabled, all fields enter the same ranking procedure and undergo a polynomial test. Bisection then starts from a lower endpoint of zero. The comparison measures the combined effect of all three uses of the bound.

Each design receives three paired repetitions. The first mode alternates by repetition and by rank in order of increasing field count, with ties broken by case index. The timer includes conversion to integer coefficients, screening when active, ordering, polynomial tests, bisection, checks at both final bracket endpoints on the limiting field, and evaluation of the witness. Frame solution, file input and output, worker startup and construction of shared Bernstein transforms are outside the timed interval.

Tables
------

measurements.csv gives one row per nominal minimum in the paired sets. CaseIndex and Mask refer to results/combinations/section_combinations.csv. Lower and Upper enclose the limit. Member and Load identify the controlling field. AtUnit gives the decision at unit amplitude. First gives the starting mode for the first pair. On and Off denote use and omission of the analytical bound. The Candidates, TestedFields and Tests columns give the numbers of fields entering the ranking, fields receiving a polynomial test, and calls to the polynomial routine during the search, respectively. The last count includes bisection. The two final endpoint checks enter the timing but are excluded from the search counts. Columns ending in _s give elapsed seconds. RatioOffOn divides the median time without screening by the median time with screening for that design.

summary.csv pools the designs overall and by three consecutive groups of 14 ranks. Counts are sums. InitialExcluded_pct is the percentage of fields removed before ranking and TestReduction_pct is the percentage reduction in polynomial calls. Median times summarize the per-design medians. RatioMedian is the median of the paired ratios. RatioSums divides the sums of the per-design median times. These timing statistics describe the amplitude calculation on fixed designs.
