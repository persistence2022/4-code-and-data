function [ids,projection]=design_project_seed(sections,seed,p)
allowed=design_allowed_sections(sections,p);design_allowed_sections(sections,p,seed);
seed=seed(:);ids=seed;candidate=find(allowed);
properties=[sections.Area_mm2,sections.W_mm3,sections.I_mm4,sections.RadiusGyration_mm];
rule=repmat("retained-original-row",numel(ids),1);scores=ones(numel(ids),1);
for g=1:numel(ids)
    if allowed(ids(g)),continue;end
    ratio=properties(candidate,:)./properties(ids(g),:);
    minimum=min(ratio,[],2);dominating=find(all(ratio>=1,2));
    if ~isempty(dominating)
        [~,order]=sortrows([sections.Area_mm2(candidate(dominating)),candidate(dominating)],[1 2]);
        selected=dominating(order(1));rule(g)="minimum-area-geometric-dominance";
    else
        [~,order]=sortrows([-minimum,sections.Area_mm2(candidate),candidate],[1 2 3]);
        selected=order(1);rule(g)="maximum-minimum-geometric-ratio";
    end
    ids(g)=candidate(selected);scores(g)=minimum(selected);
end
projection=struct('OriginalSectionID',seed,'ProjectedSectionID',ids,'Changed',ids~=seed);
projection.Table=table((1:numel(ids)).',seed,ids,ids~=seed,rule,scores, ...
    VariableNames={'GroupID','OriginalSectionID','ProjectedSectionID','Changed','Rule','MinimumGeometricRatio'});
projection.Scope='Seed initialization using A, W, I and radius of gyration; all physics are reevaluated after projection.';
assert(all(allowed(ids)));
end
