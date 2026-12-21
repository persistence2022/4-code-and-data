# Competing stability envelopes in discrete lattice tower sizing under continuously varying load directions

## Reproducing the study

The repository root is the **Data and Code** directory. All paths in this guide start here. Extract the complete archive to a short path with UTF-8 filenames or clone the [repository](https://github.com/persistence2022/4-code-and-data.git). Preserve the directory structure and use a working copy.

## Linking the analyses to the paper

The MATLAB entry point run_study.m covers the field experiments, structural analyses and catalogue searches. Each of the following analyses uses the supplied inputs or results and has its own instructions.

1. [Bounded rotations](angular/README.md) reproduce the sector tests, field classifications and onset brackets in Table S19.
2. [Reassessment](reassessment/README.txt) evaluates 1,728 constraint intervals for 192 fixed returns.
3. [Load phase](phase_validation/README.md) solves the frame at five force–moment angles for Table 4, the paired set in Tables 6 and S24 and Section S9.2. The first analysis compares 48 pairs of search returns. The second compares the same phase requirements across all 152 nominally feasible section assignments and selects minimum masses.
4. [Search policies](comparison/README.txt) reproduce Tables 5 and S20. Each trial counts requests for structural decisions.
5. [Fatigue sensitivity](fatigue/README.txt) reproduces Table S21 at the original controlling members.
6. [Candidate sets](extended_choices/README.md) compare all four searches, add the sections from acceptable a01 designs and enumerate 374 assignments for Table S22.
7. [Phase diagnostics](phase_diagnostics/README.md) reconstruct the critical force and moment contributions and compare the 24 phase orders in Section S9.2. The [additional phase analysis](phase_diagnostics/extension/README.md) covers 11 further designs.
8. [Rotation and selection](extended_rotation/README.md) calculate the 11 additional all-member limits and combine the rotation and phase results for the paired and expanded sets in Tables 6 and S24.
9. [Analytical screening](screening_benchmark/README.txt) measures the time to bracket the all-member limit in 42 nominal minima with and without the bound in Eqs. (21) and (S30). See Table S23.
10. [Selection across candidate sets](selection_comparison/README.md) reproduces all six requirements in Tables 6 and S24 and the section comparisons for case 34 in Section S9.7.
11. [The endpoint sensitivity analysis](endpoint_sensitivity/README.md) reconstructs the 125 fixed designs, evaluates the uniform and direction-dependent factors in Eqs. (22) and (23) and supplies the results for Section S9.8 and Table S25.
12. [The common candidate analysis](constraint_comparison/README.md) isolates the change in minimum mass due to each stability requirement for the four candidate sets in Table S26.
13. [End-moment weighting across phases](phase_weighting/README.md) classifies the 1,115 design–phase pairs for Table 7 and Tables S27 and S28. It uses the original section inventory and the inclusion relation in Eq. (24).
14. [Weighted catalogue search](weighted_search/README.md) applies the signed component factors throughout the a01 and a11 searches and crosses the two search rules with the two final checks in Table S29.
15. [The phase analysis after weighted sizing](search_phases/README.md) evaluates the returns of those searches at five phases and compares direct and recombined sections for Table S30.

The baseline search uses unit endpoint factors. Its a00 and a10 searches omit the endpoint requirement and supply the same returns for both search rules. Unless a column explicitly indicates a different condition, the weighted calculations use the original local axes. A change in the axes in Table S28 rotates only the projections used by the endpoint factors. A change in applied phase requires equilibrium under the changed loads. A rotation of the quadratic moment in the switching analysis keeps all end actions fixed.

The 340 paired assignments use sections returned by a10 and a11. The expanded set adds 34 distinct assignments. Among these 374 assignments, 163 meet the nine nominal requirements with unit factors. Applying end-moment weighting in the original axes admits 223. The paired Mask and the expanded Choice are separate identifiers. For the merged results always retain the source, case number and assignment index.

## Getting started

The calculations use MATLAB R2024b (24.2.0.2712019) with its standard JVM and Python 3.12 with NumPy 2.3.5. The primary analyses used Python 3.12.14. The additional selection and timing calculations used Python 3.12.16. The weighted searches and the additional stability and phase calculations used MATLAB R2024b and Python 3.12.16. The measurements use Windows and one MATLAB computational thread. The optional graphics tools have separate dependencies in figure_export. MATLAB and Microsoft Office are installed separately.

In a terminal in Data and Code, using the Python installation selected for the study, run

    python -m pip install -r requirements.txt
    python -c "import sys; print(sys.executable)"

Open MATLAB in Data and Code. Use the absolute executable path printed by the second command. For example, on Windows

    options = study_config();
    options.PythonExecutable = 'C:/Python312/python.exe';
    options.OutputRoot = tempname;
    report = run_study(options);

Alternatively, set the environment variable STUDY_PYTHON before calling study_config. Use a different, empty destination name for each call. The directory must not yet exist and must be outside Data and Code. Each call copies project to this destination and runs on that copy. Keep sufficient space for the project copies, intermediate files and search histories.

To run another analysis in the same session, for example

    options.Mode = 'fields';
    options.OutputRoot = tempname;
    report = run_study(options);

The default CPUAffinityMask of 0 preserves the process affinity. On Windows a positive processor mask pins MATLAB and its child processes. Use 4 for the third logical processor if it is available. Use one uncontended processor for elapsed-time comparisons. For independent field and tower calculations, WindowWorkers selects the number of Python workers (default 4). A mask of 0 permits the workers to use different processors. Timings depend on hardware, scheduling and warm-up. The supplied time measurements and the results of a fresh timed run are separate observations.

Analyses
--------

Each name below is a value of options.Mode. The MATLAB entry point covers twelve modes. The independent analyses above have separate entry points. The evaluation subset consists of 48 of the 60 geometries. The other 12 support method development. A search on all 60 uses options.CaseIndices = 1:60. Reset options.CaseIndices = [] before the other complete analyses. The default list of search arms is {'a00','a01','a10','a11'}.


- **numeric (default)**  Test polynomial identities, interval bounds, analytic examples, the optimized kernels and scaled ray exits. Compare the factorial response with an independent calculation. Recompute the four directional inequalities, 192 role-specific masses and 20 baseline plus 32 restoration states. See project/results and design in the output directory.

- **optimization**  Run the four catalogue searches. With an empty selection, run the evaluation partition. Set CaseIndices to 1:60 for all 240 returns. Arms can restrict the list. Search budgets are in cb_protocol.m. Compare section choices, mass, constraint outcomes, bounds and evaluation counts against the reference searches in optimization/compared_returns.csv.

- **common**  Independently rebuild the nine checks for the 174 distinct returned designs and map the results to 240 search roles. See project/results/structure/common9.

- **mechanisms**  Compute the orientation and amplitude grids, their convergence, factorial interventions and fixed-amplitude direction tests. See the two mechanisms directories under project/results and project/results/continuous.

- **fields**  Reconstruct the selected members and load rows. Determine continuous orderings, full-circle switches, amplitude intervals, peak counts and moment-scale contrasts. See rotations and the field-selection and release tables in the output directory. In rotations, affine_contact.csv gives the analytic interior maximum for the field with an amplified affine excess above 1e-9. Its two slopes are derivatives with respect to normalized station.

- **combinations**  Enumerate the paired section sets from a10 and a11, solve each design and assemble the one-group comparisons. The full cohort gives 340 assignments. See combinations.

- **refinement**  Re-evaluate the critical strength and fatigue quantities using the supplied paired choices. Reconstruct fatigue damage and resolve the initial strength intervals. See refinement.

- **ordered**  Search the same paired section sets by increasing member mass. Reuse the known parent outcomes. Compare the first feasible mass with enumeration and analyse differences by geometry template. See ordered and structural_contrasts.

- **towers**  Recover every distinct member–load field for the 152 feasible assignments. Bracket the all-rotation amplitude limit, verify the upper witnesses by direct rotation, reconstruct local interaction traces and compute the mass–amplitude frontiers by geometry. See member_fields and towers.

- **statistics**  Recompute timing ratios, template resampling and stopping comparisons from the supplied measurements. Use this mode for the timing estimates reported in the article.

- **timing**  Measure five kernels with three cyclically ordered repetitions at 1,344 nominal and 144 near-endpoint inputs. The benchmark runs 22,320 calls. The numerical comparisons use the supplied reference results. See project/results/continuous/kernel.

- **stopping**  Remeasure full-gap and threshold stopping and compare three screening cascades with the shared checker on 48 fixed harmonic states. See project/results/structure/benchmark and integration.

The modes deliberately start from common inputs. For instance, towers and refinement use the supplied section assignments in results/combinations, and statistics uses the supplied timing rows. To compare independent runs, join on the identifiers below. Full-cohort summary calculations in combinations, ordered and towers use the empty case selection. An explicit subset of eligible case numbers provides a shorter run without those summaries.

Inputs and conventions
----------------------

The three workbooks in project/vendor/computation/data/raw/workbooks retain the original worksheet values and formulas. The solver uses two workbooks specified in project/vendor/computation/config/run_config.json. Markov矩阵.xlsx supplies the My and Mz cycle distributions for fatigue calculations. Tubular.xlsx supplies the geometry of the upper tubular segment for frequency calculations.

### Historical designs and diameter units

Supplementary materials.xlsx is a reference archive. Its sheet "Optimized results for LTH tower" lists 6,452 historical designs. Cells D5:D6456 give the bottom outer diameter of the lattice segment in metres (15–35 m), as specified in J3. The original header in D4 reads "Db  (mm)". Multiply the values in D5:D6456 by 1,000 to convert them to millimetres. For example, 19 in D5 represents 19,000 mm. Column G gives the mass of the lattice segment in kilograms for each historical design. The sheet "Information on Tubular Segment" contains the same values and formulas as Tubular.xlsx.

### Study geometries and starting sections

In project/vendor/computation/data/derived/cohort.csv, Db_mm already gives the study diameter in millimetres. The 48 evaluation geometries (Partition = test) span 16,000–36,000 mm, or 16–36 m in Table S9. The other 12 geometries form the development set. CaseIndex and CaseName identify the study geometry. GeometryFamily and TopologyLabel describe its geometry and bracing layout.

For the evaluation set, values 3–10 in the Slot column correspond to templates 1–8 in Table S9. Nseg counts vertical bays, Eta is the top-to-base diameter ratio and Nedge gives the actual number of legs. V bracing adds one leg to templates 1, 3, 5 and 7 (cases 53, 55, 57 and 59). Use Nedge directly for these cases.

ParentArchiveIndex and ParentCaseName identify the archived design that supplied the starting sections. ParentMass_kg in cohort.csv gives its mass on the source geometry before section transfer. A historical design with the same geometry can have a different mass. Use ParentCaseName to trace the source design and reserve column G for the historical designs.

The solver matches CaseName to project/vendor/computation/config/prepared_models.json. Each InputPath is relative to project/vendor/computation and has a SHA-256 checksum. The corresponding input.mat supplies the finite-element model, section catalogue, transferred seed and configuration. The search projects the seed onto the admissible catalogue and evaluates the sections on the study geometry.

### Paired designs and reference masses

For each evaluation geometry, the paired parents are the designs returned by a10 (spatial stability) and a11 (spatial and endpoint stability). Both undergo the same nine final checks. In results/design/paired_a10_a11_all48.csv, BeforeMass_kg and AfterMass_kg give the a10 and a11 masses, respectively. In results/combinations/section_combinations.csv, Mask = 0 selects a10 and Mask = 2^GroupsChanged − 1 selects a11. The two masks coincide when the sections are identical.

Two result tables use ParentMass_kg for different comparisons.

    results/structural_contrasts/comparison.csv
    Geometry corresponds to CaseIndex. ParentMass_kg gives the mass of the lightest feasible parent. The entry "no pass" means neither parent passed all nine checks.

    results/towers/frontiers.csv
    ParentMass_kg gives the mass of the feasible parent with the greatest lower bound on the all-rotation amplitude limit. Match ParentMask to Mask in results/towers/directional_radius.csv for the same CaseIndex to recover that design and its bounds.

For example, in case 4, a10 is lighter and a11 has the higher amplitude limit. The two tables therefore report the a10 and a11 masses, respectively.

### Fields, units and identifiers

project/input contains harmonic coefficients and the controlling fields. The general set selects one leg and one brace per geometry by seed slenderness and retains 14 distinct load rows per member. Member and load identifiers are local to a geometry. The controlling set contains the distinct spatial or endpoint controllers of the ten gains. General and controlling fields can overlap.

The analysis uses N, mm, N·mm, MPa and kg. Angles in columns labelled deg are in degrees. The theoretical angles are in radians. Interactions and the station coordinate are dimensionless. Positive P denotes compression. End I is at station zero. At the original amplitude the quadratic term equals its coefficient vector at midspan. The original relative rotation is zero. An all-rotation limit varies the direction of that term at fixed end actions.

The first and second digits of Arm activate the spatial and endpoint stability checks in the search. CaseIndex and Arm identify a return. PhysicalIndex joins roles with identical geometry and ordered sections. CaseIndex and Mask identify a paired design. Starting with the least significant bit, each bit corresponds to a group in ChangedGroupOrder. A value of 1 selects its a11 section and 0 selects its a10 section. An unchanged group has no bit. Pairs share parents, designs share geometries and six evaluation geometries share a template. Repeated timings, targets, rotations and pairs are nested observations.

Scientific results
------------------

project/results holds the field, mechanism, timing and structural measurements. project/code contains the field methods and numerical checks. project/vendor contains the structural and interaction modules. design_analysis contains mass reconstruction and section interventions. mechanics contains the analyses of rotating fields, paired assignments, whole towers and timing statistics.

results/rotations covers both zero margin and the one-millionth ordering margin. amplitude_windows.csv and robust_windows.csv enclose the respective transition intervals. peak_counts.csv gives inner and outer coverage. class_counts.csv reports the sampled amplitudes under the positive margin. The controlled ratio in moment_scale_counts.csv compares peak quadratic moment with peak end moment.

In project/results/continuous/mechanisms/factorial_interventions.csv the response values use 17 significant digits to preserve binary64 precision. For differences near machine precision, read the columns with Python's csv module and float or use pandas.read_csv with float_precision='round_trip'. For each ID, Amplitude, Amplification and CrossTerm, subtract the smallest JGrid from the largest over the 13 rotations. The corresponding ranges are in direction_contrasts.csv.

results/design identifies the paired returns, gains, changed sections, governing members and restorations. results/combinations distinguishes the initial section bounds from the refined decisions. In returned_decisions.csv and paired_decisions.csv use FinalLower, FinalUpper and FinalStatus for the resolved strength decisions. The initial interval straddles the threshold in two roles of the same design in case 3 and in two paired assignments. Both paired strength checks pass after refinement. Other violations determine rejection. See strength_refinement.csv, fatigue_resolution.csv and cycle_damage.csv for the detailed calculations.

results/ordered lists mass-ordered choices and additional evaluations. results/structural_contrasts gives template-weighted comparisons and the exact resampling distribution. results/towers maps each feasible assignment to its limiting bracket and witness. survival.csv counts retained assignments, geometries and original minima. radius_changes.csv compares neighbouring feasible choices. geometry_effects.csv counts increases and decreases by geometry and after each omission. The mean of FallFraction assigns equal weight to each geometry with at least one paired change. contacts.csv identifies the limiting fields. unit_crossings.csv and rotation_traces.csv describe cases 10 and 24. mass_capacity.csv identifies the nondominated assignments in ascending mass order. frontiers.csv summarizes each geometry, including the feasible parent with the largest amplitude limit. For the complete towers analysis, omission_summary.csv recomputes the contrasts after removing one geometry or one or two whole templates. The full set occupies the first row. Omitted gives case numbers for geometry deletions and template numbers for template deletions. The calculations use the paired search returns, ordered counts and moment-scale contrasts supplied with the study together with the tower limits. OriginalGap and MatchedGap give brace minus leg switch counts for complete templates and are blank for single-geometry deletions. PairPercent weights individual one-group changes equally. GeometryPercent averages the corresponding fractions over geometries with eligible changes. ReductionPercent measures the reduction in new structural analyses relative to enumeration. The timing measurements are in project/results and results/statistics.

Timing comparisons
------------------

Mode statistics computes the primary ratios from project/results/continuous/kernel/benchmark_rows.csv, project/results/structure/benchmark/paired_timing_rows.csv and project/results/structure/integration/integration_timing_rows.csv. In each case take the median of three elapsed times per method within each input, form the numerator-to-denominator ratio, then take the median over inputs. For field-level resampling, first take the median within each geometry. The field and geometry medians are distinct statistics.

In results/statistics, kernel_session_a.csv and kernel_session_b.csv supply two further sets of 22,320 elapsed times. Match Scenario and FieldIndex to the primary file for field identifiers, thresholds and numerical outputs. Each column ending in _s gives elapsed seconds for the named method and repeat number. The methods poly, norm, hybrid, poly_fast and hybrid_fast use the same cyclic order as in the primary file. The suffix _fast denotes reuse. The two files use the same 1,488 field and threshold pairs. Repeated timings supply no new fields. Mode timing runs a new measurement and writes its own ratios.

In structural_session.csv, use Comparison to select stopping or cascade and join CaseIndex, Method, Repetition and OrderPosition to the corresponding primary file. Elapsed_s is the full call duration in seconds. The file contains 288 stopping and 576 cascade calls. The denominator is the shared threshold routine within each comparison. Mode stopping runs new paired measurements. Mode statistics combines the supplied sessions in measurement_sensitivity.csv. It reports each session separately. Keys a and b identify distinct sessions within the same comparison.

In the numeric output, project/validation/continuous/mechanisms/ray_matlab_validation.csv distinguishes finite and infinite ray exits in ExpectedClass. The Expected and Actual columns use Inf for unbounded exits. Relative errors apply only to positive finite references.

## Figures

[Figure_key.csv](Figure_key.csv) maps figure numbers to the keys used by the reconstruction programs. [figure_data.csv](figure_data.csv) locates the numerical inputs and editable artwork. The [Figures](Figures) directory contains the 24 MATLAB sources and three editable PowerPoint diagrams. See the [export guide](figure_export/README.txt) and [style guide](figure_export/VECTOR_STYLE.md) for reconstruction and export.
