function allowed=design_allowed_sections(sections,p,ids)
allowed=isfinite(sections.T_mm)&sections.T_mm>0&sections.T_mm<p.ManufacturingTableThicknessLimit_mm;
for f={'Area_mm2','W_mm3','I_mm4','RadiusGyration_mm','Fy_MPa','DoverT'}
    a=sections.(f{1});allowed=allowed&isfinite(a)&a>0;
end
assert(any(allowed),'design:EmptyCatalogue','The declared catalogue domain is empty.');
if nargin>=3
    assert(isnumeric(ids)&&isreal(ids)&&all(isfinite(ids))&&all(ids>=1&ids<=height(sections)&ids==fix(ids)),'design:SectionID','Invalid original catalogue row IDs.');
    allowed=allowed(ids);
end
end
