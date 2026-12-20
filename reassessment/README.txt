Reassessment of archived search returns
========================================

With reassessment inside Data and Code, run from Data and Code

    python -B reassessment/verify_decisions.py

Only the Python standard library is needed. Leave assertions enabled. The script writes reassessment/decisions.csv, replacing an earlier copy of that file. The options --root and --out specify an alternative Data and Code directory and an alternative CSV file, respectively.

The procedure holds all returned sections and load conditions fixed. It uses the 48 geometries marked test in project/vendor/computation/data/derived/cohort.csv. The two arm digits activate the spatial and endpoint stability checks during the original search. All four returned designs per geometry are reassessed against the same criteria. A physical design shared across arms retains a separate row in each arm.

Inputs and verification
-----------------------

Read FinalLower, FinalUpper and FinalStatus in results/combinations/returned_decisions.csv. A check passes with an upper bound at most 1.00000001. A lower bound above that level identifies a violation. The script requires resolved final decisions and checks all 1,728 evaluation rows. This includes strength decisions refined after the initial assessment. An infinite upper bound for a rejected design is allowed when a lower witness has already established a violation. For the full nine checks, the script verifies agreement with CommonNineStatus in project/vendor/computation/data/derived/response_tables/S4/all_searches.csv. It also compares the changes from a10 to a11 against results/design/paired_a10_a11_all48.csv.

Output
------

The first four rows have CaseIndex equal to ALL. Their outcome columns give the number of passes among the 48 geometries for each arm. The next 192 rows show the individual decisions in order of geometry and arm, with 1 for a pass and 0 for a failure. Template is Slot minus two. Failed lists the violated checks under the original nine requirements. An empty list means that all pass.

    g1  Strength
    g2  Spatial stability
    g3  Slenderness
    g4  Diameter-to-thickness ratio
    g5  Transition drift
    g6  S1 fatigue
    g7  Rated frequency
    g8  Elastic combined-beam stress
    g9  Member-end stability envelope

Nine applies all nine checks. CommonSeven omits g2 and g9. StabilityPair applies only g2 and g9. DropG1 through DropG9 omit one check at a time and retain the other eight. EndpointLower and EndpointUpper give the original g9 bounds.

For a10 and a11, Transition10to11 records the paired outcome under the nine checks. Count each geometry only once, for example by filtering to a10. R1005, R1010 and R1020 use levels 1.005, 1.010 and 1.020 for g9 alone, keeping all other requirements unchanged. A failure of another requirement is sufficient for rejection. No alternative endpoint level is applied to a00 or a01, so those cells are empty.
