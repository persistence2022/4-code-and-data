# Rotation limits and selection across candidate sets

Use MATLAB R2024b, Python 3.12 and the root requirements. The inputs are the nominal choices in extended_choices, the five-phase results in phase_validation and phase_diagnostics/extension, and the paired limits in results/towers.

From the repository root in MATLAB, choose a new directory outside the repository and run

    addpath('extended_rotation')
    directory = tempname;
    rotation_fields(fullfile(pwd,'extended_choices','assignments.csv'),directory)
    disp(directory)

In a terminal at the repository root, replace FIELD_DIRECTORY with the path printed above. Choose a new destination for the CSV.

    python extended_rotation/limits.py "FIELD_DIRECTORY" "OUTPUT.csv" --workers 2

The supplied limits.csv contains all 11 additional nominal passes, covering 25,508 combinations of member and load row. The temporary field names use the integer Choice from extended_choices, independent of the paired Mask. The structural model and the bound calculation use mechanics/structural_fields.m and mechanics/tower_radius.py. The threshold is 1.00000001, the trial ceiling is three and the terminal interval width is 2⁻³⁰. A field at the upper endpoint gives a strict violation. UnitAlignedAtWitness evaluates alignment at unit amplitude at the limiting position and load direction.

For the combined assessment, use the supplied results or place the regenerated input tables at the same paths in a working copy. From the root, choose a new output directory and run

    python extended_rotation/selection.py "OUTPUT_DIRECTORY"

The resulting membership.csv, minima.csv and survival.csv supply the paired and expanded results in Tables 6 and S24 for five requirements. Use selection_comparison for the three central phases combined with rotation and for the direct search results. The primary set consists of 152 nominal passes among 340 assignments. The expanded set also includes the 11 new passes. In the two tables with design identifiers, Source and Index together distinguish a paired Mask from an additional Choice in each case. The expanded minima can come from either source.

Central uses the phases 75°, 90° and 105°. Five also includes 60° and 120°. Each phase tests both stability envelopes after re-equilibration. Rotation requires the spatial check for all interior rotations at unit amplitude with nominal end actions. Both requires Five and Rotation on the same design. The other seven constraints retain their nominal values. Added_kg compares the selected design to the lightest nominal pass in its own set. ChangedMinima counts qualifying geometries for which this increment is positive.
