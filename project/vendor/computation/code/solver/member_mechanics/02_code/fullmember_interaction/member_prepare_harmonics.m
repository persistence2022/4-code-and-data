function h=member_prepare_harmonics(raw,groupID)
h=raw;n=h.NumberOfElements;nc=h.NumberOfLoadCases;
if nargin<2,groupID=(1:n).';end
h.GroupID=groupID(:);h.NumberOfGroups=max(groupID);
h.ActionI0=[-raw.P0(1,:);-raw.P0(5,:);-raw.P0(6,:)];
h.ActionJ0=raw.P0([7 11 12],:);
h.ActionIc=[-raw.Pc(1,:);-raw.Pc(5,:);-raw.Pc(6,:)];
h.ActionJc=raw.Pc([7 11 12],:);
h.ActionIs=[-raw.Ps(1,:);-raw.Ps(5,:);-raw.Ps(6,:)];
h.ActionJs=raw.Ps([7 11 12],:);
q=zeros(3,n);len=zeros(1,n);
for e=1:n
    c=h.System.ElementCache{e};len(e)=c.Length;
    q(:,e)=(c.FGravityLocal(1:3)+c.FGravityLocal(7:9))/c.Length;
end
q=repmat(q,1,nc).*repelem(h.Config.Load.Matrix(:,5).',n);
L=repmat(len,1,nc);
h.SpatialQuadratic=[zeros(1,n*nc);q(3,:).*L.^2/2;-q(2,:).*L.^2/2];
h.AxialScale=h.Area.*h.FDesign*h.UtilizationTarget;
h.BendingScale=h.W.*h.FDesign*h.UtilizationTarget;
h.PointwiseCompressionConvention='P(s)=max(0,-N(s)); stability extends continuously to pure bending at P=0, dominated there by strength.';
h.MomentConvention='Common sectional moments: I=-raw nodal moments; J=+raw nodal moments; local distributed gravity retained inside each member.';
end
