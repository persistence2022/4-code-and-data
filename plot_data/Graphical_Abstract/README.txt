Graphical abstract. Competing stability envelopes in discrete lattice tower sizing under continuously varying load directions

Tower geometry and constraints

Files tower_nodes_m.csv and tower_elements.csv reproduce the case 54 model from Data and Code/plot_data/Fig01. The coordinates are in metres. NodeI and NodeJ are one-based indices into the node table. The drawing uses an orthographic projection with azimuth 25 degrees and elevation 8 degrees.

The 36 physical members connect nodes 1–16. All six degrees of freedom are fixed at nodes 1–4. Dashed lines indicate rigid kinematic constraints between the load point (node 17 at 87.5 m) and nodes 13–16 (81.9 m). The model applies forces and moments at node 17.

The finite-element input is Data and Code/project/vendor/computation/data/derived/prepared_models/test/CB_V_E4_Eta044_Db20000_N03/input.mat. The fields model.Nodes, model.Elements, model.BaseNodes, model.MasterNode and model.TopSlaveNodes define the structure. The routines lt_constraint_matrix.m and direction_direction_harmonics.m implement the rigid transformation and the harmonic loads.

The figure uses three levels of evidence. The tower illustrates the common mechanical model with case 54 geometry. The rotation experiment applies to a single field of case 34. The design comparison covers the 48 evaluation geometries.

The 13 rows of direction_response.csv come from Data and Code/project/results/continuous/mechanisms/factorial_interventions.csv. The selected field is case34_a10_E42_L8 at amplitude 2 with amplification and the cross term enabled. The abscissa is the rotation of the quadratic moment contribution relative to its original direction. The ordinate is JminusRGrid. The line connects grid estimates at 15-degree increments.

The inequalities at 0 and 120 degrees follow from independent continuous decisions in direction_certificates.csv, which reproduces Data and Code/plot_data/Fig06/fixed_amplitude_direction_certificates.csv. Both comparisons hold with the original amplification and with amplification switched off. An infinite JCertifiedUpper denotes the absence of an upper certificate when a strict point witness establishes a violation.

The paired_designs.csv and newly_feasible_designs.csv files reproduce paired_a10_a11_all48.csv and paired_a10_a11_gain10.csv in Data and Code/plot_data/Fig10. The two bars show passes under nine common constraints for a10 (spatial stability in search, 32/48) and a11 (joint stability, 42/48). The separate 105-degree reanalysis concerns the two stability constraints alone. See phase_validation/phase_counts.csv in Data and Code. At 105 degrees 25 designs pass both checks in each search group.

The PowerPoint file contains editable shapes, vector paths, individual sample markers and native Office equations.

The full-circle comparison uses the entry and exit amplitudes of case34_a10_E42_L8 in Data and Code/results/rotations/amplitude_windows.csv. The count of switching fields at unit amplitude is in class_counts.csv under general, amplification on. The separation for the count is one millionth of a unit of interaction.

The additional count of seven switching fields with new violations comes from angular/results/sectors.csv at a sector half-width of 180 degrees. For the manuscript figure, panel (g) shows an illustrative 30-degree half-width on either side of the reference contribution. Panel (h) shows the five moments at 60, 75, 90, 105 and 120 degrees to the force.
