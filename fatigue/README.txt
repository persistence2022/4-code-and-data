Fatigue sensitivity at the original controlling members
========================================================

Run from Data and Code.

    python -B fatigue/frozen.py

Python 3.12 and NumPy 2.3.5 were used. The script also accepts --root pointing to Data and Code and --out pointing to another results directory. Keep assertions enabled. Each run replaces the three result tables of the same names. 

Question and scope
------------------

For each of the 340 paired section assignments, how does the damage at its original controlling member change when only the treatment of mean stress changes? The same member need not control two different assignments. Within each assignment the member, critical angle, wall thickness, member class, transfer coefficients and cycle counts stay fixed across scenarios. We use MemberLo from the original fatigue refinement. The input reports the same MemberHi in each row. Near-tied members can exist. We retain one per assignment, so these are repeated records within geometries.

The damage estimates use the sampled transfer values at the selected member in each assignment. The threshold counts refer to these member records.

Inputs and calculations
-----------------------

The script reads results/combinations/fatigue_resolution.csv, cycle_damage.csv and section_combinations.csv, as well as project/vendor/computation/data/raw/workbooks/Markov矩阵.xlsx. It checks the worksheet headers for full cycle ranges and uses 1,437 nonzero My cells and 2,570 nonzero Mz cells. Multiply cycle means and full ranges in kN m by 1e6 to obtain N mm. The two transfers k are MyTransferLo_MPa_per_Nmm and MzTransfer_MPa_per_Nmm.

For a full range R and an absolute component mean M, both in N mm, use

    S = 1.10 * 1.15 * max(1, (wall_mm / 25)^0.25) * k * R / b
    b = 1 - k * M / p

S345 uses the prescribed baseline p = 345 MPa. S355 changes only p to 355 MPa. NoMean sets b = 1. Each retained b must be positive. There is no additional static mean. Below the knee use S^5 / 10^b5 per cycle. At and above the knee use S^3 / 10^b3. The triples (knee in MPa, b3, b5) are (41.52, 11.855, 15.091) for legs and (26.32, 11.261, 14.101) for other members. Sum cycle-count-weighted damage from the two components. Recompute the two original component damages and the sum to absolute tolerance 1e-10, and check that the baseline lies within the archived refined interval up to the same tolerance.

Outputs
-------

* results/members.csv gives the selected member and sampled angle, component damages and total damage in each scenario.
* results/sensitivity.csv counts records above 1.00000001. CrossDown and CrossUp refer to the side of this threshold relative to S345. CasesWithDown counts distinct affected geometries. WithinOnePercent counts totals in [0.99, 1.01]. Delta is the alternative total minus the original total.
* results/case34.csv shows the substitution in group 7 for two sections in group 8. Groups 2 through 6 retain a11. Masks 31 and 63 use a10 in group 8 and select members 25 and 21. Masks 95 and 127 use a11 in group 8 and select member 17. Deltas subtract the first mask from the second.
