function out=cb_evaluate_uncached(model,sections,ids,cfg,p,final)
if nargin<6,final=true;end
assert(all(design_allowed_sections(sections,p,ids)),'design:CatalogueDomain','All selected catalogue rows must satisfy the declared manufacturing domain.');
started=tic;opts=p.Direction;opts.ExportFatigueHarmonics=true;opts.ActiveMetrics=p.ActiveMetrics;active=p.ActiveMask;
raw=direction_direction_harmonics(model,sections,ids,cfg,opts);
h=member_prepare_harmonics(raw,model.Elements.GroupID);
h.Config.Optimization.GrowTolerance=p.FeasibilityTolerance;
n=h.NumberOfElements;ng=height(model.Groups);nc=h.NumberOfLoadCases;
slender=zeros(n,1);dt=slender;phi=slender;lambda=slender;thickness=slender;
for e=1:n
    cache=h.System.ElementCache{e};s=sections(cache.SectionID,:);
    if model.Elements.MemberClass(e)==1
        factor=cfg.Design.EffectiveLengthFactorLeg;limit=cfg.Design.LegSlendernessLimit;
    else
        factor=cfg.Design.EffectiveLengthFactorBrace;limit=cfg.Design.BraceSlendernessLimit;
    end
    lambda(e)=factor*cache.Length/s.RadiusGyration_mm;
    slender(e)=lambda(e)/(limit*cfg.Design.UtilizationTarget);
    dt(e)=s.DoverT/(90*235/p.GradeYield_MPa);thickness(e)=s.T_mm;
    phi(e)=column_phi_select(lambda(e),s.Fy_MPa,cfg.Material.E,p.PrimaryRepairColumnCurve,p.GradeYield_MPa,p.PhiPolicy);
end
h.Phi=repmat(phi.',1,nc);
fatigue=fatigue_fatigue_constraints(h,model,cfg,p.FatigueStep_deg);
modalCfg=cfg;modalCfg.Frequency.NumberOfModes=max(p.FrequencyModes);
modal=lt_modal_analysis(model,h.System,sections,ids,modalCfg);
freq=constraint_frequency_constraints(modal.Frequencies_Hz,p);
assert(all(isfinite(modal.Frequencies_Hz))&&all(modal.Frequencies_Hz>0),'design:InvalidModes','Positive finite modal frequencies required.');
fixed=[max(slender),max(dt),fatigue.Upper,freq.Ratio];
threshold=1-p.OptimizationMargin+p.FeasibilityTolerance;
screen=member_screen_lower(h);cert=struct();
if final
    opts.AngularRangeDeg=[0 360];opts.AbsoluteTolerance=1e-5;opts.DecisionThreshold=NaN;
    if any(screen.Values(p.ActiveMetrics)>1+p.FeasibilityTolerance)||any([fixed(1:2),fatigue.Lower,freq.Ratio]>1+p.FeasibilityTolerance)
        opts.DecisionThreshold=1+p.FeasibilityTolerance;
        stage='fresh-final-violation-decision';
    else
        stage='fresh-final-full-accuracy';
    end
    cert=cb_certify(h,opts,'continuous');
    lower=cert.Summary.LowerBound.';upper=cert.Summary.UpperBound.';groupULS=cert.GroupUpper;
else
    opts.DecisionThreshold=threshold;
    if any(screen.Values(p.ActiveMetrics)>threshold)||any(fixed>threshold)
        lower=screen.Values;upper=[inf inf inf];groupULS=screen.GroupLower;
        stage='candidate-lower-or-independent-rejection';
    else
        cert=cb_certify(h,opts,'continuous');
        lower=cert.Summary.LowerBound.';upper=cert.Summary.UpperBound.';groupULS=cert.GroupUpper;
        stage='candidate-bounded-decision';
    end
end
elastic=elastic_certify_checked(h,model,sections,ids,opts);
memberEnd=endpoint_certify(h,opts);
values=[upper(1:2),fixed(1:2),upper(3),fixed(3:4),elastic.Upper,memberEnd.Upper];
lowerValues=[lower(1:2),fixed(1:2),lower(3),fatigue.Lower,freq.Ratio,elastic.Lower,memberEnd.Lower];
assert(~any(isnan(values))&&~any(isnan(lowerValues))&&all(lowerValues<=values+1e-10),'design:InvalidBounds','Constraint intervals must be ordered and contain no NaN.');
names=["Strength";"Stability";"Slenderness";"DoverT";"TransitionDrift";"S1Fatigue";"RatedFrequency";"ElasticCombinedBeamGuard";"MemberEndStabilityEnvelope"];
state=repmat("unresolved",9,1);state(values<=1+p.FeasibilityTolerance)="pass";state(lowerValues>1+p.FeasibilityTolerance)="violation";
out.ConstraintTable=table(names,lowerValues.',values.',state,VariableNames={'Constraint','Lower','Upper','Status'});
out.MaximumRatio=max(values(active));out.MaximumLower=max(lowerValues(active));
directionConverged=~isempty(fieldnames(cert))&&all(cert.Summary.Converged(p.ActiveMetrics));
out.Feasible=final&&directionConverged&&elastic.Converged&&(~active(9)||memberEnd.Converged)&&all(state(active)=="pass");
out.OptimizationAcceptable=all(values(active)<=threshold);
out.DecisionResolved=out.OptimizationAcceptable||any(lowerValues(active)>threshold);
out.GridFeasible=out.OptimizationAcceptable;out.EvaluationStage=stage;
out.DirectionConverged=directionConverged;out.DirectionCertificate=cert;
out.MemberEndStability=memberEnd;out.ElasticSection=elastic;out.Fatigue=fatigue;out.Modal=modal;out.Frequency=freq;
out.FrequencySensitivity=cell(size(p.SensitivitySpeedRatioRanges,1),1);
for k=1:numel(out.FrequencySensitivity)
    out.FrequencySensitivity{k}=constraint_frequency_constraints(modal.Frequencies_Hz,p,p.SensitivitySpeedRatioRanges(k,:));
end
groupValues=zeros(ng,9);groupValues(:,1:2)=groupULS;
groupValues(:,3)=accumarray(h.GroupID,slender,[ng 1],@max,0);
groupValues(:,4)=accumarray(h.GroupID,dt,[ng 1],@max,0);
groupValues(:,5)=lower(3);if ~isempty(fieldnames(cert)),groupValues(:,5)=upper(3);end
groupValues(:,6)=fatigue.GroupRatio;groupValues(:,7)=freq.Ratio;groupValues(:,8)=elastic.GroupUpper;groupValues(:,9)=memberEnd.GroupUpper;
activeIDs=find(active);[out.GroupRatio,idx]=max(groupValues(:,active),[],2);out.GroupGoverning=names(activeIDs(idx));
out.GroupConstraintValues=groupValues;out.ConstraintNames=names;
out.GroupConstraintValueScope='Certificate upper bounds for bounded candidates; sampled ULS lower bounds guide repair after a rejected screen.';
out.Mass_kg=lt_compute_mass(model,sections,ids,cfg.Material);out.SectionID=ids;
out.Scope=p.Scope;out.FinalFreshEvaluation=final;out.Seconds=toc(started);
out.Phi=phi;out.Lambda=lambda;out.WallThickness_mm=thickness;
out.ManufacturingTableThicknessCovered=all(thickness<p.ManufacturingTableThicknessLimit_mm);
out.SearchArm=p.SearchArm;out.ActiveMask=active;
if final,out.PreparedState=h;end
out.Diagnostics=h.Diagnostics;out.Elements=n;out.Groups=ng;out.LibrarySize=height(sections);
end
