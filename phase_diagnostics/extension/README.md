# Additional equilibrated phase calculations

The 40 rows of extended_choices/assignments.csv describe all choices in the three geometries with enlarged section sets. The calculation selects the 11 rows outside the paired sets that pass all nine nominal checks. Each is examined at 60°, 75°, 90°, 105° and 120°, giving 55 records. The remaining seven design checks retain their values at 90°.

Run in MATLAB R2024b with the repository root as the current directory.

~~~matlab
root = pwd;
destination = tempname;
addpath(fullfile(root,'phase_diagnostics','extension'));
phase_extension(root,destination);
disp(destination)
~~~

The optional third argument supplies an alternative path to the recomputed assignments.csv. Use a destination that does not yet exist. The function rebuilds the frames, applies the loads and bounds both interaction maxima using the method in [phase_validation](../../phase_validation/README.md). The interval width target is 2 × 10⁻⁸. The common direction spans the full circle at each prescribed phase.

The output phase_designs.csv uses the columns of phase_validation/phase_designs.csv. Here Case and Mask correspond to CaseIndex and Choice in extended_choices/assignments.csv. This Mask is local to the enlarged set. A paired mask with the same number can designate a different assignment. To pool both datasets, retain the source set as part of the key or match by CaseIndex and the ordered SectionIDs vector. IncludedAngle_deg is the prescribed relative angle. Delta_deg is its offset from 90°. J and R denote spatial and endpoint interaction. JointStatus is pass if both upper estimates are at most 1.00000001. An exceedance requires a lower estimate above the threshold. MemberRowCount counts the member and load-row combinations for one assignment at one phase.

For these 11 assignments the numbers passing both checks at 60°, 75°, 90°, 105° and 120° are 9, 10, 11, 7 and 2. Seven pass the three central phases. Two pass all five, both in case 25. Each phase requirement applies to a single fixed section assignment.
