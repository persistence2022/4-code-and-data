function p=member_optimization_protocol()
p=constraint_optimization_protocol();
p.ProtocolName='fullmember_interaction';
p.Direction.InitialStepDeg=30;p.Direction.GridStepDeg=1;
p.Direction.AbsoluteTolerance=1e-5;p.Direction.MaxIntervals=20000;
p.Direction.InitialSpatialEdges=[0 1];
p.CandidateDecisionThreshold=1-p.OptimizationMargin+p.FeasibilityTolerance;
p.Scope='Continuous member interaction, drift, slenderness, diameter-to-thickness and modal checks with the component means of the nominal Markov fatigue model.';
p.ExperimentStatus='Paired evaluations on the prescribed geometry families.';
end
