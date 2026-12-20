function p=cb_protocol(arm)
if nargin<1,arm='a11';end
assert(ismember(string(arm),["a00","a01","a10","a11"]));
arm=char(arm);
p=design_protocol();p.ProtocolName='catalogue_search';p.SearchArm=char(arm);
p.ActiveMask=true(1,9);p.ActiveMask(2)=arm(2)=='1';p.ActiveMask(9)=arm(3)=='1';
p.ActiveMetrics=find(p.ActiveMask([1 2 5]));
p.MaximumEvaluations=48;p.MaximumGrowIterations=25;p.MaximumPolishSweeps=1;
p.PolishCandidatesPerGroup=2;
p.SearchConstraintCount=nnz(p.ActiveMask);p.ConstraintCount=p.SearchConstraintCount;
p.ActiveFinalRule='Fresh active-metric gaps <=1e-5 and active upper bounds <=1+1e-8.';
p.FinalDecisionRule=p.ActiveFinalRule;p.EvaluatedConstraintCount=9;
p.CandidateDecisionRule='All active upper bounds <=1-1e-4+1e-8; inactive intervals recorded separately.';
p.Route=['control-boundary-' arm '-search-common-nine-fresh'];
p.CommonFinalRule='One additional fresh design_evaluate with all nine active; record pass, violation or unresolved.';
p.EvaluationBudget='48 seed/repair/polish +1 active final +1 separate common-nine final; diagnostics and timing counted separately.';
p.SearchScope='Constraint-switch effect under a fixed deterministic budgeted search; not a global optimum assertion.';
p.NumericBoundScope='Real-arithmetic envelopes with explicit floating margin; independent precision checks accompany practical certificates.';
p.CachePolicy='Only repeated identical nonfinal queries may reuse hash-bound cached evaluations; all final checks bypass cache.';
p.CacheFolder='';p.TraceFolder='';
end
