function e=elastic_prepare(h,model,sections,ids)
n=h.NumberOfElements;nc=h.NumberOfLoadCases;
assert(height(model.Elements)==n&&size(h.P0,1)==12&&size(h.P0,2)==n*nc);
assert(isequal(size(h.P0),size(h.Pc),size(h.Ps))&&all(isfinite([h.P0(:);h.Pc(:);h.Ps(:)])));
assert(isfield(h,'SpatialQuadratic')&&isequal(size(h.SpatialQuadratic),[3,n*nc]), ...
 'elastic:PreparedHarmonics','Use raw harmonics processed by member_prepare_harmonics.');
e.I0=-h.P0(1:6,:);e.J0=h.P0(7:12,:);
e.Ic=-h.Pc(1:6,:);e.Jc=h.Pc(7:12,:);
e.Is=-h.Ps(1:6,:);e.Js=h.Ps(7:12,:);
e.Q=zeros(6,n*nc);e.Q(5:6,:)=h.SpatialQuadratic(2:3,:);
g=model.Elements.GroupID(:);assert(all(g>=1&g==fix(g))&&numel(ids)>=max(g));
sid=ids(g);ss=sections(sid,:);R=ss.D_mm.'/2;r=R-ss.T_mm.';
assert(all(r>0)&&all(h.UtilizationTarget>0&h.UtilizationTarget<=1));
e.InvA=repmat(1./ss.Area_mm2.',1,nc);e.InvW=repmat(1./ss.W_mm3.',1,nc);
e.TorsionScale=repmat(R./ss.J_mm4.',1,nc);
e.ShearScale=repmat((R.^2+R.*r+r.^2)./(3*ss.I_mm4.'),1,nc);
e.InvResistance=repmat(1./(ss.FDesign_MPa.'*h.UtilizationTarget),1,nc);
assert(all(isfinite([e.InvA e.InvW e.TorsionScale e.ShearScale e.InvResistance])));
e.NumberOfElements=n;e.NumberOfLoadCases=nc;e.GroupID=g;e.NumberOfGroups=max(g);
e.ElementIndex=repmat(1:n,1,nc);e.LoadCaseIndex=repelem(1:nc,n);
e.SectionID=sid;e.UtilizationTarget=h.UtilizationTarget;
e.Convention="I=-raw nodal actions1:6; J=+raw7:12; M includes consistent distributed gravity.";
end
