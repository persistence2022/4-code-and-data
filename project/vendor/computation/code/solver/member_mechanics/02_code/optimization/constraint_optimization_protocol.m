function p = constraint_optimization_protocol()
p.ProtocolName='structural_constraints';
p.StabilityCriterion='resultant-088-guard';
p.StabilityEvaluator=[];
p.AngularStep_deg=1;p.FatigueStep_deg=1;
p.Direction=direction_default_direction_options();
p.Direction.AbsoluteTolerance=1e-5;p.Direction.MaxIntervals=20000;
p.Direction.ExportFatigueHarmonics=true;
p.FrequencyHarmonics=[1 3];
p.RatedRotorFrequency_Hz=0.1595;
p.RotorSpeedRatioRange=[1 1];
p.FrequencyUncertaintyFraction=0.05;
p.RequiredFrequencySeparation=0.15;
p.FrequencyModes=1:6;
p.SensitivitySpeedRatioRanges=[1 1;0.9 1.1;0.8 1.2];
p.FeasibilityTolerance=1e-8;
p.OptimizationMargin=1e-4;
p.AcceptanceDirectionMode='continuous';
p.MaximumEvaluations=320;p.MaximumGrowIterations=25;p.MaximumPolishSweeps=4;
p.PolishCandidatesPerGroup=12;
p.MaximumRepairRatio=1.5;
p.FrequencyRepairRatio=1.10;
p.Scope='Linear tower response with the specified structural constraints.';
end
