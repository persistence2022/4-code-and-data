# Endpoint moment factors and transverse reference axes

## Scope and inputs

Use the nominal 90° angle between applied force and bending moment. Hold each returned section assignment fixed. The four searches on 48 geometries return 139 distinct designs, of which 125 pass the seven requirements other than spatial and endpoint stability. Rebuild those 125 frames, recover the harmonics for every member and the 14 distinct load rows, and re-evaluate both stability checks. The sensitivity calculation changes only the moment term in the endpoint rule.

The program reads the model index in project/vendor/computation/config/prepared_models.json, the corresponding MATLAB input files and the curve b table in the solver directory. The group sections and ten pairs are in results/design/group_geometry_and_mass.csv and results/design/paired_a10_a11_gain10.csv. Design identifiers come from results/structural_contrasts/fixed_designs.csv. The comparison uses the final decisions and numerical intervals in results/combinations/returned_decisions.csv. Each PhysicalIndex identifies one geometry and section assignment across all searches returning that design.

## Reproduction

In MATLAB R2024b, start in the Data and Code directory. Use the following commands to write the five CSV files to a new directory.

    root = pwd;
    addpath(fullfile(root,'endpoint_sensitivity'))
    output = tempname;
    endpoint_sensitivity(root,output)

The file endpoint_sensitivity.m includes the frame assembly and interpolation routines from the independent equilibrium calculation in phase_validation. The frame uses linear elasticity, rigid transfer to the transition, the specified member releases and the original section catalogue. The maximum active compression over all member ends and directions is tested against the corresponding Euler force before evaluating the interaction. The decision threshold is 1.00000001.

## Coefficients

Let p be the larger end compression, clipped at zero, divided by the axial resistance. Let m be the larger end moment norm divided by the bending resistance and rho the same active compression divided by the Euler force. The interaction at a common load direction is p + beta m / (1 - 0.88 rho).

For a uniform beta, the critical coefficient is the infimum of (1.00000001 - p)(1 - 0.88 rho) / m over positive m, members, load rows and directions. For each of the 20 designs in the paired sensitivity study the axial term is strictly below the threshold everywhere. The program bounds the maximum of the reciprocal ratio and inverts the two endpoints.

The gradient comparison uses the product of the two axis factors from the end-moment-ratio expression in GB 50017–2017, clause 8.2.4. This provision concerns circular beam-columns without large transverse forces or concentrated moments within the segment. The comparison retains the study's prescribed end compression, unit plasticity factor, resistance model and interior self-weight treatment. On each axis, express section moments in common local coordinates and divide the signed component of smaller magnitude by the signed component of larger magnitude. Equal signs give a positive ratio, opposite signs a negative ratio. If both components on an axis are exactly zero, assign the ratio 1 and hence a factor of 1. A single zero gives a ratio of 0. With ratio r, the axis factor is 1 - 0.35 sqrt(rho) (1 - r). The product is applied to m before maximization.

Local axis 1 points from I to J. Axis 2 is the unit vector parallel to the cross product of the global vertical with axis 1. When the absolute vertical direction cosine exceeds 0.95 the global first axis replaces the vertical reference. Axis 3 completes the right-handed frame. At a reference rotation w, the new moment components are M2 cos(w) + M3 sin(w) and -M2 sin(w) + M3 cos(w). Only the component ratios change in this comparison. The constitutive axes, releases, forces and physical moment vectors stay fixed.

## Numerical bounds

For the endpoint searches, begin with 16 equal angular intervals. For angular width h in radians, use the linear interpolation remainder h²/8 times an upper bound on the norm of the second derivative of each harmonic. The bounds use the axial harmonic amplitude and the Frobenius norm of the moment harmonic matrix, each maximized over both ends. For the gradient rule, enclose each end component by its two angular endpoint values expanded by the corresponding remainder and a numerical buffer. Overlapping intervals for the two signed end components on an axis allow a ratio of 1. For disjoint intervals the largest ratio occurs at one of the four corner combinations. Use the upper ratios and lower compression in the factors, and the upper compression and moment in the remaining terms.

An upper bound on the weighted end moment for arbitrary transverse axes is the larger end norm minus 0.35 sqrt(rho) times the norm of the end moment difference. In an angular interval, use the lower bound on compression and the minimum distance between the rectangles enclosing the two normalized end moments for the subtracted term. A lower bound valid in all axes follows from a product of at least (1 - 0.70 sqrt(rho))². Evaluate this lower expression at 32 equally spaced load directions over the circle and retain the largest value over all fields.

Bisect all remaining candidate intervals until the estimated width is below 5 × 10⁻⁹ for endpoint maxima and the reciprocal coefficient. The spatial search uses the interpolation bounds described for the load phase calculations with target width 2 × 10⁻⁸. These numerical estimates use binary64 arithmetic with a buffer of 10⁻¹¹. Witness identifiers refer to points supporting the reported bounds. Nearly coincident maxima can have different witnesses at different resolutions.

## Output columns

- fixed_designs.csv contains the 125 designs. Arms lists the searches returning the same design. SectionIDs follows increasing group index. Fields counts distinct member and load-row pairs. PeakEulerRatio is the maximum active compression relative to Euler force. J, R and Gradient denote spatial stability, unit-factor endpoint stability and gradient-weighted endpoint stability in the original axes. Pass columns use 1 for acceptance and 0 for rejection. Four designs reach or exceed the Euler force. Inf records rejection by this domain test, NaN marks the unused factor and the member and load row identify the maximum Euler ratio.
- critical_coefficients.csv gives the lower and upper estimates of the critical uniform factor and its limiting point for a10 and a11 in the ten geometries where the original endpoint rule changes acceptance.
- endpoint_envelopes.csv gives the five uniform-factor comparisons and the original-axis gradient comparison for these same 20 designs. BetaAtWitness is the uniform factor or the product of the two axis factors at the reported point.
- axis_bounds.csv covers the 121 designs within the Euler domain. LowerAllAxes is a lower bound for every choice of axes. UpperEnvelopeLower and UpperEnvelopeUpper bracket the maximum of the common upper expression. Only UpperEnvelopeUpper is used to establish acceptance for every choice of axes. The witness columns refer to the common upper expression.
- axis_projections.csv gives the gradient-weighted maximum for each of these 121 designs after reference rotations of 22.5° and 45°.

Angles are in degrees. LoadRow is the original one-based row index. CompressionRatio, MomentRatio and EulerRatio give p, m and rho. MI2, MJ2, MI3 and MJ3 are signed end components divided by the bending resistance. EndRatio2 and EndRatio3 are the two signed component ratios. To obtain the two-by-two counts, cross JPass with RPass or GradientPass. For a rotated frame join on PhysicalIndex, filter on AxisRotation_deg and compare Upper to the threshold. Retain the four Euler-domain failures in the cell where both checks fail.