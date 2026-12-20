function phase_extension(dataRoot,outDir,assignments)
if nargin<3, assignments=fullfile(dataRoot,'extended_choices','assignments.csv'); end
if nargin<2, outDir=tempname; end
assert(~isfolder(outDir),'Use a new output directory.'); mkdir(outDir)
vendor=fullfile(dataRoot,'project','vendor','computation');
dsg=fullfile(dataRoot,'results','design');
cases=readtable(fullfile(dsg,'paired_a10_a11_all48.csv'),TextType="string");
designs=readtable(assignments,TextType="string");
assert(height(designs)==40 && nnz(designs.InPair==0)==34)
designs=designs(designs.Status=="pass" & designs.InPair==0,:);
assert(height(designs)==11 && numel(unique(designs.CaseIndex))==3)
models=jsondecode(fileread(fullfile(vendor,'config','prepared_models.json')));
gb=readtable(fullfile(vendor,'code','solver','structural_design','02_code','code_consistency','gb50017_table_D_ab.csv'),TextType="string");
gb=gb(gb.Curve=="b",:);
rows={}; crit=1+1e-8; target=2e-8;
assert(height(cases)==48)
for j=1:height(cases)
    c=cases.CaseIndex(j);
    if ~ismember(c,designs.CaseIndex), continue; end
    file=models(strcmp({models.CaseName},cases.CaseName(j))).InputPath;
    raw=load(fullfile(vendor,file),'model','cfg','sections');
    [lm,id]=unique(raw.cfg.Load.Matrix,'rows','stable');
    assert(numel(id)==14 && isequal(id(:)',setdiff(1:16,[5,13])))
    sub=designs(designs.CaseIndex==c,:);
    for h=1:height(sub)
        mask=sub.Choice(h);
        idx=str2double(split(sub.SectionIDs(h),';'));
        assert(numel(idx)==height(raw.model.Groups))
        sec=raw.sections(idx,:);
        [basis,coefficients,meta]=solve_frame(raw.model,raw.cfg,sec,gb);
        for delta=[0 -30 -15 15 30]
            [I,K,Q,k,elem,loadid]=harmonics(basis,coefficients,lm,id,delta);
            [loJ,hiJ,J,emax]=envelope(I,K,Q,k,false,target);
            [loR,hiR,R]=envelope(I,K,Q,k,true,target);
            assert(hiJ-loJ<=target+1e-12 && hiR-loR<=target+1e-12)
            rows(end+1,:)={c,mask,delta,90+delta,numel(elem),loJ,hiJ,elem(J(1)),loadid(J(1)),rad2deg(J(2)),J(3),loR,hiR,elem(R(1)),loadid(R(1)),rad2deg(R(2)),emax,label(loJ,hiJ,crit),label(loR,hiR,crit),label(max(loJ,loR),max(hiJ,hiR),crit),meta.mass};
            assert(abs(meta.mass-sub.Mass_kg(h))<1e-6 && meta.loadResidual<1e-8)
        end
    end
end
out=cell2table(rows,'VariableNames',{'Case','Mask','Delta_deg','IncludedAngle_deg','MemberRowCount','J_lower','J_upper','J_member','J_row','J_angle_deg','J_station','R_lower','R_upper','R_member','R_row','R_angle_deg','CompressionEulerMax','J_status','R_status','JointStatus','Mass_kg'});
assert(height(out)==55 && all(out.JointStatus~="open") && all(out.JointStatus(out.Delta_deg==0)=="pass"))
writetable(out,fullfile(outDir,'phase_designs.csv'))
for delta=[-30 -15 0 15 30]
    z=out(out.Delta_deg==delta & out.JointStatus=="pass",:);
    disp([90+delta height(z) numel(unique(z.Case))])
end
end

function t=label(lo,hi,crit)
t="open";
if hi<=crit,t="pass";elseif lo>crit,t="exceeds";end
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

function [I,K,Q,k,elem,loadid]=harmonics(P,C,lm,id,delta)
n=size(P,1); nl=height(lm);
lc=zeros(7,nl,3);
lc([1 4 7],:,1)=[lm(:,5),lm(:,4)/1e6,lm(:,2)/1e10]';
lc([2 5 6],:,2)=[lm(:,3)/1e6,-sind(delta)*lm(:,1)/1e11,cosd(delta)*lm(:,1)/1e11]';
lc([3 5 6],:,3)=[lm(:,3)/1e6,-cosd(delta)*lm(:,1)/1e11,-sind(delta)*lm(:,1)/1e11]';
M=reshape(permute(reshape(reshape(P,[],7)*lc(:,:),n,6,nl,3),[1 3 2 4]),[],6,3);
elem=repmat((1:n)',nl,1);loadid=repelem(id(:),n);
B=C(elem,:);Q=B(:,4:5).*repelem(lm(:,5),n)./B(:,2);
A=M./B(:,[1 2 2 1 2 2]);
I=reshape(A(:,1:3,:),[],9); K=reshape(A(:,4:6,:),[],9);
k=.88*B(:,1)./B(:,3);
end

function [lo,hi,pt,ratio]=envelope(I,K,Q,k,ends,tol)
norm2=@(x) sqrt(sum(x.^2,2));
an=max(norm2(I(:,[4 7])),norm2(K(:,[4 7])));
am=max(norm2(I(:,[5 6 8 9])),norm2(K(:,[5 6 8 9])));
q=norm2(Q); ds=abs(I(:,1)-K(:,1))+norm2(I(:,[4 7])-K(:,[4 7]));
n=max([zeros(size(k)),I(:,1)+norm2(I(:,[4 7])),K(:,1)+norm2(K(:,[4 7]))],[],2);
m=max(norm2(I(:,2:3))+norm2(I(:,[5 6 8 9])),norm2(K(:,2:3))+norm2(K(:,[5 6 8 9])));
ratio=max(k.*n)/.88; assert(ratio<1)
if ~ends,m=m+q/4;end
coarse=n+m./(1-k.*n);
idx=(1:numel(k))'; p=idx*0; lo=-inf; pt=[];
for t0=[0 pi/2 pi 3*pi/2]
    for s0=[0 .5 1]
        a=point(I,K,Q,k,idx,p+t0,p+s0,ends); [best,j]=max(a);
        if best>lo,lo=best;pt=[idx(j) t0 s0];end
    end
end
id=find(coarse>=lo-1e-11);
nt=16; f=repmat(id,nt,1); t=repelem((0:nt-1)'*(2*pi/nt),numel(id));
s=zeros(size(f)); w=s+2*pi/nt; h=s+double(~ends); eta=1e-11;
for level=1:80
    tt=[t;t+w];ss=[s;s];ff=[f;f];
    if ~ends,tt=[tt;tt]; ss=[ss;ss+[h;h]]; ff=[ff;ff]; end
    vals=point(I,K,Q,k,ff,tt,ss,ends);
    [best,j]=max(vals);
    if best>lo,lo=best;pt=[ff(j) tt(j) ss(j)];end
    T=max(reshape(vals,numel(f),[]),[],2);
    ea=am(f).*w.^2/8+(1+T.*k(f)).*an(f).*w.^2/8;
    es=q(f).*h.^2/4;
    variance=k(f).*(an(f).*w+ds(f).*h).^2/4;
    upper=T+(ea+es+variance)./(1-k(f).*n(f));
    hi=max(lo,max(upper))+eta;
    if hi-lo+eta<tol,lo=lo-eta;return;end
    keep=upper>=lo-eta;
    splitS=(es+k(f).*(ds(f).*h).^2/4)>(ea+k(f).*(an(f).*w).^2/4);
    dw=w.*(1-.5*(~splitS)); dh=h.*(1-.5*splitS);
    s=[s(keep);s(keep)+h(keep)-dh(keep)];t=[t(keep);t(keep)+w(keep)-dw(keep)];
    f=[f(keep);f(keep)];w=[dw(keep);dw(keep)];h=[dh(keep);dh(keep)];
    assert(~isempty(f))
end
error('Excessive adaptive interpolation depth.')
end

function y=point(I,K,Q,k,f,t,s,ends)
x=cos(t);z=sin(t);
a=I(f,1:3)+x.*I(f,4:6)+z.*I(f,7:9);
b=K(f,1:3)+x.*K(f,4:6)+z.*K(f,7:9);
if ends
    p=max(0,max(a(:,1),b(:,1)));
    m=max(hypot(a(:,2),a(:,3)),hypot(b(:,2),b(:,3)));
else
    v=a+(b-a).*s;
    mm=v(:,2:3)+Q(f,:).*(s.*(1-s));
    p=max(0,v(:,1)); m=hypot(mm(:,1),mm(:,2));
end
y=p+m./(1-k(f).*p);
end


