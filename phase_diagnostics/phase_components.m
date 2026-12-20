function phase_components(dataRoot,outDir)
if nargin < 1, dataRoot = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
vendor=fullfile(dataRoot,'project','vendor','computation');
models=jsondecode(fileread(fullfile(vendor,'config','prepared_models.json')));
gb=readtable(fullfile(vendor,'code','solver','structural_design','02_code','code_consistency','gb50017_table_D_ab.csv'),TextType="string");
gb=gb(gb.Curve=="b",:);
cases=readtable(fullfile(dataRoot,'results','design','paired_a10_a11_all48.csv'),TextType="string");
choices=readtable(fullfile(dataRoot,'results','combinations','section_combinations.csv'),TextType="string");
angles=readtable(fullfile(dataRoot,'phase_validation','phase_designs.csv'),TextType="string");
parents=readtable(fullfile(dataRoot,'phase_validation','phase_envelopes.csv'),TextType="string");
extra=parents(parents.Case==25 & parents.Arm=="a10",:);
extra.Mask=zeros(height(extra),1);
extra.Mass_kg=repmat(cases.BeforeMass_kg(cases.CaseIndex==25),height(extra),1);
angles=[angles;extra(:,angles.Properties.VariableNames)];
assignments=unique(angles(:,{'Case','Mask'}),'rows');
assert(height(assignments)==153 && height(angles)==765)
rows=cell(2*height(angles),18);
n=0;
for j=1:height(assignments)
    c=assignments.Case(j); mask=assignments.Mask(j);
    name=cases.CaseName(cases.CaseIndex==c);
    raw=load(fullfile(vendor,models(strcmp({models.CaseName},name)).InputPath),'model','cfg','sections');
    index=choices.CaseIndex==c & choices.Mask==mask;
    assert(nnz(index)==1)
    sections=str2double(split(choices.SectionIDs(index),';'));
    [P,C,meta]=solve_frame(raw.model,raw.cfg,raw.sections(sections,:),gb);
    x=sortrows(angles(angles.Case==c & angles.Mask==mask,:),'IncludedAngle_deg');
    assert(all(abs(x.Mass_kg-meta.mass)<1e-6) && meta.loadResidual<1e-8)
    for i=1:height(x)
        gamma=x.IncludedAngle_deg(i);
        for check=["J" "R"]
            e=x.(check+"_member")(i); ell=x.(check+"_row")(i); theta=x.(check+"_angle_deg")(i);
            loadRow=raw.cfg.Load.Matrix(ell,:);
            F=loadRow(3)/1e6; M=loadRow(1)/1e11;
            w=[loadRow(5);F*cosd(theta);F*sind(theta);loadRow(4)/1e6; ...
               M*cosd(theta+gamma);M*sind(theta+gamma);loadRow(2)/1e10];
            a=reshape(squeeze(P(e,:,:))*w,3,2)./C(e,[1 2 2])';
            if check=="J"
                s=x.J_station(i);
                b=a*[1-s;s];
                p=max(0,b(1)); m=norm(b(2:3)+C(e,4:5)'*w(1)*s*(1-s)/C(e,2));
                sp=s; sm=s;
            else
                [p,ip]=max(a(1,:));
                [m,im]=max(vecnorm(a(2:3,:)));
                sp=ip-1;sm=im-1;
                if p<=0, sp=NaN; p=0; end
            end
            rho=p*C(e,1)/C(e,3);
            amp=1/(1-.88*rho);
            value=p+amp*m;
            assert(rho<1 && abs(value-x.(check+"_lower")(i))<1e-8)
            n=n+1;
            g=raw.model.Elements.GroupID(e);
            rows(n,:)={c,mask,gamma,check,e,g,ell,theta,sp,sm,p*C(e,1)/1e3,m*C(e,2)/1e6,p,m,rho,amp,amp*m,value};
        end
    end
end
results=cell2table(rows,'VariableNames',{'Case','Mask','Phase_deg','Check','Member','Group','LoadRow','ForceDirection_deg', ...
    'CompressionStation','MomentStation','Compression_kN','Moment_kNm','p','m','EulerRatio','Amplification','AmplifiedBending','Interaction'});
writetable(results,fullfile(outDir,'witness_components.csv'))
end

function [P,coef,meta]=solve_frame(m,cfg,s,gb)
n=size(m.Nodes,1); nd=6*n; ne=height(m.Elements);
C=speye(nd); mast=6*(m.MasterNode-1)+(1:6);
for slave=m.TopSlaveNodes(:)'
    d=m.Nodes(slave,:)-m.Nodes(m.MasterNode,:);
    W=[0 -d(3) d(2);d(3) 0 -d(1);-d(2) d(1) 0];
    C(6*(slave-1)+(1:6),mast)=[eye(3) -W;zeros(3) eye(3)];
end
kept=setdiff(1:n,[m.BaseNodes(:);m.TopSlaveNodes(:)]);
C=C(:,reshape((6*(kept(:)-1)+(1:6))',[],1));
E=cfg.Material.E; G=cfg.Material.G; density=cfg.Material.Density;
assert(cfg.Design.UtilizationTarget==.8 && cfg.Design.EffectiveLengthFactorLeg==1 && cfg.Design.EffectiveLengthFactorBrace==1)
D=s.D_mm; di=D-2*s.T_mm;
A=pi*(D.^2-di.^2)/4; I=pi*(D.^4-di.^4)/64; W=2*I./D;
K=zeros(nd); F=zeros(nd,7); F(mast,2:7)=diag([1e6,1e6,1e6,1e11,1e11,1e10]);
v=cell(ne,1); coef=zeros(ne,5); meta.mass=0;
for e=1:ne
    a=m.Elements.NodeI(e); b=m.Elements.NodeJ(e); g=m.Elements.GroupID(e);
    ix=[6*(a-1)+(1:6),6*(b-1)+(1:6)];
    z=m.Nodes(b,:)-m.Nodes(a,:); L=norm(z); x=z/L;
    y=[-x(2),x(1),0]; if abs(x(3))>.95,y=[0,-x(3),x(2)];end
    y=y/norm(y); rot=[x;y;cross(x,y)]; T=kron(eye(4),rot);
    q=-density*A(g)*cfg.Material.Gravity*rot(:,3);
    H=zeros(12); w=zeros(12,1);
    H([1 7],[1 7])=E*A(g)/L*[1 -1;-1 1];
    H([4 10],[4 10])=G*2*I(g)/L*[1 -1;-1 1];
    for r=(1+[-1 1]/sqrt(3))/2
        dd=[12*r-6, L*(6*r-4),6-12*r,L*(6*r-2)]/L^2;
        N=[1-3*r^2+2*r^3,L*r*(1-r)^2,3*r^2-2*r^3,L*(r^3-r^2)];
        B=zeros(2,12); S=zeros(3,12);
        S(1,[1 7])=[1-r r];
        B(1,[2 6 8 12])=dd; B(2,[3 5 9 11])=dd.*[1 -1 1 -1];
        S(2,[2 6 8 12])=N; S(3,[3 5 9 11])=N.*[1 -1 1 -1];
        H=H+E*I(g)*L/2*(B'*B); w=w+L/2*(S'*q);
    end
    h=find(m.Release(e,:)); j=setdiff(1:12,h);
    if ~isempty(h)
        Hjj=H(j,j)-H(j,h)*(H(h,h)\H(h,j));
        w(j)=w(j)-H(j,h)*(H(h,h)\w(h));w(h)=0;
        H(:)=0; H(j,j)=Hjj;
    end
    H=(H+H')/2; K(ix,ix)=K(ix,ix)+T'*H*T; F(ix,1)=F(ix,1)+T'*w;
    v{e}={ix,H*T,w};
    lam=L/sqrt(I(g)/A(g)); u=lam*sqrt(355/235);
    if u>max(gb.LambdaOverEpsilon)
        lb=lam*sqrt(s.Fy_MPa(g)/E)/pi; z1=.965+.3*lb+lb^2;
        phi=2/(z1+sqrt(z1^2-4*lb^2));
    else
        phi=interp1(gb.LambdaOverEpsilon,gb.Phi,u);
    end
    f=.8*s.FDesign_MPa(g);
    coef(e,:)=[phi*A(g)*f,W(g)*f,pi^2*E*I(g)/L^2,q(3)*L^2/2,-q(2)*L^2/2];
    meta.mass=meta.mass+density*A(g)*L;
end
Kr=C'*K*C; active=any(Kr,2); C=C(:,active); Kr=Kr(active,active);
V=C'*F; d=1./sqrt(diag(Kr)); X=(d.*Kr.*d'); X=(X+X')/2;
[~,code]=chol(X); assert(code==0)
U=C*(d.*(X\(d.*V))); res=K*U-F;
meta.loadResidual=max(max(abs(C'*res))./max(abs(V)));
base=reshape((6*(m.BaseNodes(:)-1)+(1:6))',[],1);
T1=zeros(3,7);T2=T1;
for k=1:7
    b=F(:,k);b(base)=b(base)+res(base,k);b=reshape(b,6,[])';
    T1(:,k)=sum(b(:,1:3),1)'/1e6;
    T2(:,k)=sum(b(:,4:6)+cross(m.Nodes,b(:,1:3),2),1)'/1e11;
end
meta.forceResidual=max(abs(T1(:)));meta.momentResidual=max(abs(T2(:)));
assert(max([meta.forceResidual meta.momentResidual])<1e-7)
P=zeros(ne,6,7);
for e=1:ne
    [ix,HT,w]=v{e}{:}; p=HT*U(ix,:); p(:,1)=p(:,1)-w;
    P(e,:,:)=p([1,5,6,7,11,12],:).*[1;-1;-1;-1;1;1];
end
end
