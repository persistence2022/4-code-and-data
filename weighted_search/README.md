# Catalogue search with signed end-moment ratios

## Question and design

The comparison separates a change in the acceptance check from a change in the design selected by that check. All 48 evaluation geometries use the supplied section library, transferred seeds, material data, frame models, loads and transverse axes. The angle between the nominal horizontal force and bending moment is 90°. In the arm code, the first digit activates spatial stability and the second activates endpoint stability. All arms retain the same seven other checks.

The original search uses a unit multiplier. The second search weights the endpoint bending term by the product of two plane factors. For each local bending axis, divide the signed moment of smaller magnitude by that of larger magnitude, with both ends expressed as sectional actions. A pair of zero moments gives ratio +1. For a ratio r and active compression divided by Euler force ρ, the plane factor is 1 − 0.35√ρ (1 − r). Both factors, the larger end compression and the larger resultant end moment use the same member, load row and direction. The Euler boundary ρ ≥ 1 excludes the design. The weights use the original local axes throughout.

The modified search is required for a01 and a11. In a00 and a10, endpoint stability has no role in candidate acceptance or group repair. Those two searches retain their original section assignments. Each return is evaluated against both versions of the full nine checks.

## Reproduction

Use MATLAB R2024b and a Python interpreter with the standard library. In a clean MATLAB session, start in Data and Code. Supply an absolute interpreter path. The commands below use the STUDY_PYTHON environment variable.

    root = pwd;
    addpath(fullfile(root,'weighted_search'))
    work = tempname;
    run_weighted(root,work,getenv('STUDY_PYTHON'))

Keep the work directory outside the package. Seven tables are written directly to that directory. The unit and gradient subdirectories contain the transient search histories and solver caches. Run from Data and Code and add only the top-level weighted_search folder. The driver places private_rule first on the MATLAB path during weighted evaluations and restores the initial path after each batch.

The driver runs 96 modified searches and also repeats the original a01, a10 and a11 searches for geometries 3, 6 and 24. The Python functions compare the latter nine returns with the original section IDs, masses, evaluation counts, decisions and interval bounds. For independent workers, call weighted_trials(root,work,indices,{'a11','a01'},'gradient') with disjoint subsets of the 48 evaluation indices. After combining those result folders, continue from the unit-rule call in the driver.

## Search and interval bounds

The solver uses the original cb_protocol, cb_optimize and fresh design_evaluate routines. Each search allows 48 candidate calls including the projected seed, up to 25 repair steps and one mass-reduction sweep with at most two trials per group. A fresh active-set evaluation and a separate fresh all-nine evaluation follow. The candidate threshold is 0.99990001 and the final threshold is 1.00000001. An identical nonfinal query can reuse its value within the same search. The two final evaluations bypass the cache.

The two substituted endpoint functions apply the factors to each point and to each angular interval, including the group bounds used in repair. The original angular procedure starts with twelve 30° intervals and permits 20,000 bound evaluations. Threshold decisions can stop early. Full-accuracy endpoint evaluation targets an upper–lower gap of 10⁻⁵ in the dimensionless interaction. The two end-moment components on an axis range over a rectangle. The signed ratio has upper bound +1 if the rectangle intersects the equal-moment line. Otherwise its maximum is attained at a corner. The opposite-moment line gives the minimum. The two ratio upper bounds and the compression lower bound give an upper bound on the multiplier. The interaction uses this factor with an upper bound on the moment norm and an upper bound on compression. A cell touching the Euler boundary receives an infinite upper bound.

The independent calculation reassembles the frame from geometry, catalogue properties and releases. It uses 14 distinct load rows and the mechanics routines in endpoint_sensitivity. The target gap is 2 × 10⁻⁸ for spatial stability and 5 × 10⁻⁹ for either endpoint envelope. The maximum compression ratio is tested first. In an excluded Euler domain all three envelopes are infinite, the location identifies the Euler witness and the bending-factor fields are undefined.

## Tables

- The first 171 rows of `assignments.csv` identify the distinct assignments returned by the searches. AssignmentID 172 identifies the projected seed in geometry 24. AssignmentID is local to this analysis. SectionIDs follow ascending group order. GroupID = 0 selects the entire structure. The additional row with GroupID = 4 selects just that group of the projected seed for geometry 24. Its mass is the mass of the whole seed design.
- `envelopes.csv` gives the independent continuous maxima by AssignmentID. Spatial, Unit and Gradient denote the three stability checks. The member, original load row, direction, factor and signed ratios refer to the weighted endpoint witness when the Euler domain is admissible.
- `returns.csv` lists 192 original returns and 96 weighted returns. EndpointRule describes the endpoint calculation used in that run. ActivePass covers the active search checks. AllUnitPass and AllGradientPass apply the two complete criteria to that same assignment. Calls count queries. CandidateCacheHits is reported for the new runs. The 2,215 new candidate calls include three repeats. The 96 fresh active and 96 fresh common evaluations bring the total to 2,407 calls and 2,404 fresh evaluations, excluding separate control runs and the independent equilibrium calculations.
- `constraints.csv` gives all nine decisions and bounds for each of the 288 returns under its own endpoint rule. Original results use the final bounds in returned_decisions.csv, including two refined strength decisions. New returns use the fresh common evaluation. A rejected return may have broad intervals because an early violation suffices. The tighter spatial and endpoint values for cross-evaluation are in envelopes.csv.
- `paired.csv` crosses the search rule with the final rule in each geometry and arm. Both search columns use the same return for a00 and a10. MassChange_kg subtracts the original mass from the mass selected by the modified search. MassMinusSpatial_kg uses a10 as its reference. The mass columns include rejected returns. Restrict comparisons to jointly accepted designs when interpreting differences as feasible alternatives.
- `totals.csv` counts geometries passing all nine checks for each combination of search and acceptance rule. SameSections counts exact matches to the corresponding original arm. SameAsSpatial compares the modified search with a10.
- `seed_response.csv` shows the first repair in geometry 24. SpatialGuide is the sampled spatial lower bound after the seed has been screened out. EndpointUpper is the group upper bound at that stage. Endpoint stability is inactive in a10. The repair rule applies the active maximum before the prescribed mode-specific conversion. Group 4 starts at section 67. The spatial guide of 1.070086 leads to section 70 in a10, while the weighted endpoint upper bound of 1.082620 leads to 73 in a11. The independent group maxima are 1.070458 for spatial stability and 1.043585 for weighted endpoint stability. The distinction between repair bounds and converged physical maxima matters for discrete selection.
