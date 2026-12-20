function p=design_protocol()
p=cohort_protocol();p.ProtocolName='nine_constraint_design';
p.MaximumEvaluations=48;p.MaximumGrowIterations=25;p.MaximumPolishSweeps=1;
p.PolishCandidatesPerGroup=2;p.Scope=[p.Scope ' Welded-CHS curve-b numerical design scenario.'];
p.CandidateDecisionRule='Every upper bound <= 1-1e-4+1e-8.';
p.FinalDecisionRule='Fresh evaluation; ULS, elastic and member-end envelope gaps <=1e-5, all nine upper bounds <=1+1e-8; every catalogue thickness <40 mm.';
p.OptimizationMethod='Deterministic catalogue repair followed by one budgeted groupwise mass descent sweep.';
p.ConstraintCount=9;
p.CatalogueDomain='Original section row IDs retained; only positive finite sections with T<40 mm enter projection, proposals, polish and acceptance.';
p.SeedProjection='Retain an admissible seed row; otherwise minimize area among admissible rows dominating its A/W/I/i; if none, maximize their minimum new/old geometric ratio; ties by area then original row ID.';
p.MemberEndStability='At each common wind angle, combine the maximum end compression and maximum end resultant moment, beta=gamma=1, positive Euler domain.';
p.MaximumEvaluationsScope='At most 48 initial/repair/polish evaluations plus one mandatory fresh final evaluation.';
p.Route='nine-constraint-repair-and-mass-descent';
end
