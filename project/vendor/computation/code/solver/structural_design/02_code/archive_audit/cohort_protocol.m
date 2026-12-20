function p=cohort_protocol()
p=member_optimization_protocol();
p.ProtocolName='structural_constraints';
p.ColumnCurves={'a','b'};
p.ProfileNames={'a','b','a_analytic','b_analytic'};
p.ProfileCurves={'a','b','a','b'};
p.ProfilePhiPolicies={'table-grade-D01D02','table-grade-D01D02','analytic-D05','analytic-D05'};
p.PhiPolicy='table-grade-D01D02';p.GradeYield_MPa=355;
p.PrimaryRepairColumnCurve='b';
p.ArchiveDecisionTolerance=1e-8;
p.Direction.DecisionThreshold=1+p.ArchiveDecisionTolerance;
p.Scope='Fixed-base linear CHS lattice-tubular model, supplied ULS combinations, full member and angle domains, nominal supplied-component S1 fatigue, six flexible modes and declared rated-speed separation.';
p.ManufacturingControl='Curves a and b share the same GB table/interpolation policy; curve b defines the welded-tube design scenario.';
p.EffectiveLengthPolicy='Inherited explicit factors; unity in the indexed archive. Factors are retained per configuration and reported.';
p.SectionClassPolicy='GB50017 Table3.5.1 S3; grade yield355MPa; independent of catalogue D/t<=50.';
p.ManufacturingTableThicknessLimit_mm=40;
p.ModelCheckThreshold=1+p.ArchiveDecisionTolerance;
p.IncludeElasticEnvelope=true;
end
