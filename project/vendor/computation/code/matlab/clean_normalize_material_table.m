function [cfg,info]=clean_normalize_material_table(cfg,sections)
assert(isstruct(cfg)&&isfield(cfg,'Material'),'Clean:MaterialSchema','Material configuration required.');
m=cfg.Material;required={'Name','E','G','Density','ThicknessUpper_mm','FDesign_MPa','Fy_MPa'};
assert(all(isfield(m,required)),'Clean:MaterialSchema','Incomplete material table.');
u=m.ThicknessUpper_mm(:);fd=m.FDesign_MPa(:);fy=m.Fy_MPa(:);
assert(isnumeric(u)&&isnumeric(fd)&&isnumeric(fy)&&isreal(u)&&isreal(fd)&&isreal(fy)&&numel(u)==numel(fd)&&numel(u)==numel(fy)&&~isempty(u), ...
    'Clean:MaterialSchema','Material arrays must be real numeric vectors of equal length.');
assert(all(isfinite(fd)&fd>0)&&all(isfinite(fy)&fy>0),'Clean:MaterialNonfinite','Design and yield strengths must be finite and positive.');
old=u;normalized=false;
if any(isnan(u))
    known=strcmpi(string(m.Name),"Q355")&&m.E==206000&&m.G==79000&&abs(m.Density-7.85e-6)<1e-20 ...
        &&numel(u)==7&&isequal(u(1:6),[16;40;63;80;100;150])&&isnan(u(7)) ...
        &&isequal(fd,[305;295;290;280;270;260;250])&&isequal(fy,[355;345;335;325;315;295;285]);
    assert(known,'Clean:MaterialLegacyPattern','Unrecognized nonfinite material-table configuration; no normalization performed.');
    u(end)=inf;normalized=true;
end
assert(all(isfinite(u(1:end-1)))&&all(u(1:end-1)>0)&&(~isinf(u(end))||u(end)>0)&&~isnan(u(end))&&all(diff(u)>0), ...
    'Clean:MaterialNonfinite','Only a positive terminal infinite bound is allowed, following increasing finite bounds.');
assert(istable(sections)&&all(ismember({'T_mm','FDesign_MPa','Fy_MPa'},sections.Properties.VariableNames)), ...
    'Clean:MaterialSections','Catalogue thickness and strength fields are required.');
t=sections.T_mm(:);assert(all(isfinite(t)&t>0),'Clean:MaterialSections','Catalogue thicknesses must be finite and positive.');
before=zeros(numel(t),1);after=before;
for k=1:numel(t)
    i=find(t(k)<=old,1,'first');j=find(t(k)<=u,1,'first');
    assert(~isempty(i),'Clean:MaterialNormalizationCoverage','Historical finite table does not cover a supplied catalogue section; normalization cannot establish unchanged behavior.');
    assert(~isempty(j),'Clean:MaterialRange','Material table does not cover a supplied catalogue section.');
    before(k)=i;after(k)=j;
end
assert(isequal(before,after)&&isequal(fd(before),sections.FDesign_MPa(:))&&isequal(fy(before),sections.Fy_MPa(:)), ...
    'Clean:MaterialStrengthMismatch','Imported catalogue strengths differ from the covered material-table selections.');
if normalized,cfg.Material.ThicknessUpper_mm(end)=inf;end
status='UNCHANGED_VALID_MATERIAL_TABLE';
if normalized,status='KNOWN_Q355_TERMINAL_NAN_RESTORED_TO_POSITIVE_INFINITY';end
info=struct('Status',status,'Applied',normalized,'Field','cfg.Material.ThicknessUpper_mm(end)', ...
    'BeforeTerminal',sprintf('%.17g',old(end)),'AfterTerminal',sprintf('%.17g',u(end)), ...
    'InputShape',size(m.ThicknessUpper_mm),'OutputShape',size(cfg.Material.ThicknessUpper_mm), ...
    'CatalogueRowsChecked',numel(t),'MinimumCatalogueThickness_mm',min(t), ...
    'MaximumCatalogueThickness_mm',max(t),'MaximumSelectedMaterialBin',max(before), ...
    'BinSelectionsIdentical',true,'ImportedSectionStrengthsIdentical',true, ...
    'MutationScope','In-memory cfg copy only; original input files and fixed solvers remain unchanged.');
end
