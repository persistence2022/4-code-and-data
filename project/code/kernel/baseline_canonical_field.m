function z=baseline_canonical_field(f)
if isfield(f,'P')
 z=f;
else
 names={'ActionI0','ActionIc','ActionIs','ActionJ0','ActionJc','ActionJs'};
 for i=1:numel(names),assert(isfield(f,names{i}),'baseline:field','Missing %s',names{i});end
 ai=[f.ActionI0(:),f.ActionIc(:),f.ActionIs(:)];aj=[f.ActionJ0(:),f.ActionJc(:),f.ActionJs(:)];
 assert(isequal(size(ai),[3,3])&&isequal(size(aj),[3,3]),'baseline:field','One N,My,Mz field required.');
 z=struct('P',-[ai(1,:);aj(1,:)],'M0',ai(2:3,:),'M1',aj(2:3,:),'C',zeros(2,3));
 q=f.SpatialQuadratic;
 if isvector(q),q=[q(:),zeros(3,2)];end
 assert(isequal(size(q),[3,3])&&all(q(1,:)==0),'baseline:curvature','Curvature must have zero axial component.');
 z.C=q(2:3,:)/4;
 if isfield(f,'AxialResistance'),z.Ar=f.AxialResistance;else,z.Ar=f.Phi*f.AxialScale;end
 if isfield(f,'BendingResistance'),z.Br=f.BendingResistance;else,z.Br=f.BendingScale;end
 z.NE=f.NEuler;
end
if ~isfield(z,'AlphaNumerator'),z.AlphaNumerator=22;end
if ~isfield(z,'AlphaDenominator'),z.AlphaDenominator=25;end
assert(isequal(size(z.P),[2,3])&&isequal(size(z.M0),[2,3])&&isequal(size(z.M1),[2,3])&&isequal(size(z.C),[2,3]),'baseline:field','P,M0,M1,C must be 2 by 3.');
assert(all(isfinite([z.P(:);z.M0(:);z.M1(:);z.C(:);z.Ar;z.Br;z.NE;z.AlphaNumerator;z.AlphaDenominator])),'baseline:finite','All inputs must be finite.');
assert(z.Ar>0&&z.Br>0&&z.NE>0&&z.AlphaNumerator>=0&&z.AlphaDenominator>z.AlphaNumerator,'baseline:resistance','Require positive resistances and 0<=AlphaNumerator/AlphaDenominator<1.');
end
