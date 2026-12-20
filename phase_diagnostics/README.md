# Stability at prescribed load phases

These diagnostics use the five included angles between the applied horizontal force and bending moment. Each angle defines an equilibrium problem with a continuous common load direction. The nominal angle is 90°. The other seven design constraints retain their nominal values. The [additional combinations](extension/README.md) have a separate index.

## Components of the governing interaction

Run the following commands in MATLAB R2024b with the repository root as the current directory. The input files are the original frame models, catalogue sections and loads in project/vendor/computation, the paired assignments in results/combinations, the mass and geometry index in results/design and the equilibrated envelopes in phase_validation.

~~~matlab
root = pwd;
destination = tempname;
addpath(fullfile(root,'phase_diagnostics'));
phase_components(root,destination);
disp(destination)
~~~

The file witness_components.csv contains two records per phase for each of the 152 nominally feasible paired assignments. A separate set of ten records covers case 25, mask 0, the a10 design that fails nominal endpoint stability. This second set illustrates an interior phase maximum and is excluded from the selection counts. The full file contains 1,530 records. The key is Case, Mask, Phase_deg and Check.

Each record reconstructs the forces and moments at a sampled lower-bound witness for the spatial check J or the endpoint check R. The fields Member, Group and LoadRow identify the element, section group and original load row. ForceDirection_deg gives the common force direction at the witness. The two stations run from zero at end I to one at end J. They coincide for J and can differ for R. A missing compression station for R indicates zero active compression. A witness identifies one maximizer to the adopted tolerance, and ties may exist.

Compression_kN and Moment_kNm give active compression and the resultant moment. The dimensionless columns p and m divide these by the axial and bending resistances. EulerRatio is the active compression divided by the Euler force. Amplification equals 1/(1 − 0.88 EulerRatio). AmplifiedBending is m times Amplification, and Interaction is p plus AmplifiedBending. The calculations use the respective governing directions and stations at each phase.

## Fixed orders for additional phase checks

Run the following command at the repository root using Python 3.12 with assertions enabled. Replace OUTPUT_DIRECTORY with the destination from the MATLAB call. The supplied files can also be checked by copying witness_components.csv to an empty output folder.

~~~text
python phase_diagnostics/phase_orders.py . "OUTPUT_DIRECTORY"
~~~

The script reads phase_validation/phase_designs.csv and phase_validation/phase_envelopes.csv and checks the witness interactions against the corresponding lower estimates to an absolute tolerance of 10⁻⁸. The design threshold is 1.00000001. The script writes two tables.

- phase_outcomes.csv counts passes of both stability checks and violations of J only, R only or both. GeometriesPassing counts distinct geometries with at least one qualifying assignment.
- phase_orders.csv enumerates the 24 common fixed orders of the four additional angles. The nominal result is known. Each query retrieves both stability decisions for one assignment at one phase. After a failure the assignment leaves the active set. Each retained assignment completes all four checks. Queries1 through Queries4 count the assignments tested at each step. TotalQueries is their sum.

Checking all four additional phases for all 152 assignments requires 608 queries. Any common fixed order requires 152 first queries, at least 15 second queries and at least 13 queries at each remaining step. Four orders attain the lower bound of 193 on this set. They start at 120° and proceed to either 60° or 75°. These are counts of retrieved decisions. The seven equilibrium solutions used to generate the action coefficients can be reused across phases within an assignment. The ordering comparison treats the phases as five prescribed scenarios.
