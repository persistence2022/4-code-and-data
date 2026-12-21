function seed_response(out,indices)
% The first repair uses group bounds for endpoint stability even after
% the independent screen has already rejected the projected seed.
rows={};
for c=indices(:).'
 for label=["unit/a10","gradient/a11","unit/a11"]
    keys=split(label,'/');
    d=fullfile(out,keys(1),keys(2),sprintf("c%02d",c));
    a=load(fullfile(d,'traces','trace_001.mat'),'trace');
    b=load(fullfile(d,'traces','trace_002.mat'),'trace');
    x=a.trace; y=b.trace;
    for g=1:numel(x.SectionIDs)
        rows(end+1,:)={c,keys(1),keys(2),g,x.SectionIDs(g),y.SectionIDs(g),x.GroupConstraintValues(g,2),...
          x.GroupConstraintValues(g,9),x.GroupRatio(g),x.GroupGoverning(g)};
    end
 end
end
S=cell2table(rows,'VariableNames',{'CaseIndex','Rule','Arm','GroupID','SeedSection','FirstRepairSection','SpatialGuide',...
 'EndpointUpper','RepairRatio','Governing'});
writetable(S,fullfile(out,'seed_response.csv'))
end
