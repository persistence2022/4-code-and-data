function export_design_geometry(projectRoot, outputRoot)
if nargin<1
    projectRoot=fullfile(fileparts(fileparts(mfilename('fullpath'))),'project');
end
if nargin<2, outputRoot=fullfile(fileparts(mfilename('fullpath')),'results'); end
if ~isfolder(outputRoot),mkdir(outputRoot);end
root=fullfile(projectRoot,'vendor','computation');
prepared=jsondecode(fileread(fullfile(root,'config','prepared_models.json')));
D=readtable(fullfile(root,'data','derived','response_tables','S4','design_identities.csv'),TextType='string');
D=D(D.Partition=="test",:);
G=table();M=table();
for ci=unique(D.CaseIndex).'
    rows=D(D.CaseIndex==ci,:); rec=prepared(strcmp({prepared.CaseName},rows.CaseName(1)));
    v=load(fullfile(root,rec.InputPath),'model','sections','cfg');
    model=v.model;sections=v.sections;rho=v.cfg.Material.Density;
    edge=model.Nodes(model.Elements.NodeJ,:)-model.Nodes(model.Elements.NodeI,:);
    lengths=sqrt(sum(edge.^2,2));
    ng=height(model.Groups);
    glen=accumarray(model.Elements.GroupID,lengths,[ng,1],@sum,0);
    storedLen=accumarray(model.Elements.GroupID,model.Elements.Length_mm,[ng,1],@sum,0);
    nMembers=accumarray(model.Elements.GroupID,1,[ng,1],@sum,0);
    for k=1:height(rows)
        chunks=split(rows.OrderedGroupKey(k),';');assert(numel(chunks)==ng);
        groupMass=zeros(ng,1);catMass=zeros(ng,1);
        for g=1:ng
            z=str2double(split(chunks(g),':'));assert(z(1)==g);
            diameter=z(2);thickness=z(3);
            sid=find(sections.D_mm==diameter & sections.T_mm==thickness);assert(isscalar(sid));
            area=pi*(diameter*thickness-thickness^2);
            inertia=pi/64*(diameter^4-(diameter-2*thickness)^4);
            groupMass(g)=rho*area*glen(g);
            catMass(g)=rho*sections.Area_mm2(sid)*storedLen(g);
            row=table(ci,rows.CaseName(k),rows.Arm(k),g,sid,diameter,thickness,area, ...
                sections.Area_mm2(sid),inertia,glen(g),storedLen(g),nMembers(g),rho,groupMass(g),catMass(g), ...
                VariableNames={'CaseIndex','CaseName','Arm','GroupID','SectionID','Diameter_mm','Thickness_mm', ...
                'AnnularArea_mm2','CatalogueArea_mm2','AnnularInertia_mm4','NodalLength_mm','StoredLength_mm', ...
                'MemberCount','Density_kg_per_mm3','IndependentMass_kg','CatalogueMass_kg'});
            G=[G;row];
        end
        M=[M;table(ci,rows.CaseName(k),rows.Arm(k),sum(groupMass),sum(catMass),ng, ...
            max(abs(lengths-model.Elements.Length_mm)),max(abs(glen-storedLen)), ...
            VariableNames={'CaseIndex','CaseName','Arm','IndependentMass_kg','CatalogueMass_kg', ...
            'GroupCount','MaximumElementLengthError_mm','MaximumGroupLengthError_mm'})];
    end
end
writetable(G,fullfile(outputRoot,'group_geometry_and_mass.csv'));
writetable(M,fullfile(outputRoot,'independent_design_mass.csv'));
report=struct('MATLAB',version,'Release',version('-release'),'DesignRoles',height(M), ...
    'Geometries',numel(unique(M.CaseIndex)),'GroupRoles',height(G), ...
    'FreshFiniteElementSolves',0,'FreshOptimizationSearches',0, ...
    'MassScope','Lattice-member mass only; same scientific quantity as lt_compute_mass.', ...
    'Method','Nodal Euclidean lengths times independent annular area times recorded density.', ...
    'MaximumNodalVersusStoredMassError_kg',max(abs(M.IndependentMass_kg-M.CatalogueMass_kg)), ...
    'MaximumElementLengthError_mm',max(M.MaximumElementLengthError_mm));
fid=fopen(fullfile(outputRoot,'geometry_export_verification.json'),'w','n','UTF-8');
fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);
disp(report);
end
