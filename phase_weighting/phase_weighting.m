function phase_weighting(dataRoot,outDir)
% Compare unit and signed end-moment factors at five fixed included angles.
% Use a new output directory. Inputs are relative to the Data and Code root.
if isfolder(outDir) || isfile(outDir)
    error('Choose a new output directory.')
end
[ok,msg]=mkdir(outDir);
assert(ok && isempty(msg),'Cannot create a new output directory.')
vendor=fullfile(dataRoot,'project','vendor','computation');
dsg=fullfile(dataRoot,'results','design');
cases=readtable(fullfile(dsg,'paired_a10_a11_all48.csv'),TextType="string");
designs=readtable(fullfile(dataRoot,'results','combinations','section_combinations.csv'),TextType="string");
decs=readtable(fullfile(dataRoot,'results','combinations','paired_decisions.csv'),TextType="string");
ext=readtable(fullfile(dataRoot,'extended_choices','assignments.csv'),TextType="string");
extra=readtable(fullfile(dataRoot,'extended_choices','bounds.csv'),TextType="string");
models=jsondecode(fileread(fullfile(vendor,'config','prepared_models.json')));
gb=readtable(fullfile(vendor,'code','solver','structural_design','02_code','code_consistency','gb50017_table_D_ab.csv'),TextType="string");
gb=gb(gb.Curve=="b",:);
crit=1+1e-8;
names={'Case','Mask','Phase','Mass','JL','JU','RL','RU','GL','GU',...
       'Member','Load','Beta','AL','AU'};

% In the unit-eligible pool only J pass / R exceedance needs a new calculation.
paired=readtable(fullfile(dataRoot,'phase_validation','phase_designs.csv'),TextType="string");
added=readtable(fullfile(dataRoot,'phase_diagnostics','extension','phase_designs.csv'),TextType="string");
cand=paired(paired.J_status=="pass" & paired.R_status=="exceeds",:);
assert(~any(added.J_status=="pass" & added.R_status=="exceeds"))
assert(height(cand)==47 && height(paired)==760 && height(added)==55)
cand=sortrows(cand,{'Case','Mask'},{'descend','descend'});
rows=zeros(height(cand),numel(names));
for h=1:height(cand)
    c=cand.Case(h);
    mask=cand.Mask(h);
    ds=designs(designs.CaseIndex==c & designs.Mask==mask,:);
    assert(height(ds)==1 && ds.Status=="pass")
    state=frame(c,ds,cases,models,vendor,gb);
    row=evaluate(state,c,mask,cand.Delta_deg(h),crit);
    assert(row(6)<=crit && row(7)>crit)
    assert(row(6)>=cand.J_lower(h) && row(5)<=cand.J_upper(h))
    assert(row(8)>=cand.R_lower(h) && row(7)<=cand.R_upper(h))
    rows(h,:)=row;
end
writetable(array2table(rows,'VariableNames',names),fullfile(outDir,'phase_transitions.csv'))

% Recover every assignment that failed only the nominal endpoint screen.
rows=zeros(300,numel(names)+1);
n=0;
for add=0:1
    if add==0
        pool=designs;
    else
        pool=ext(ext.InPair==0,:);
    end
    for h=1:height(pool)
        ds=pool(h,:);
        c=ds.CaseIndex;
        if add==0
            mask=ds.Mask;
            sub=decs(decs.CaseIndex==c & decs.Mask==mask,:);
            why=sub.Constraint(sub.FinalStatus~="pass");
        else
            mask=ds.Choice;
            sub=extra(extra.CaseIndex==c & extra.Choice==mask,:);
            why=sub.Constraint(sub.Status~="pass");
        end
        assert(height(sub)==9)
        if numel(why)~=1 || why~="MemberEndStabilityEnvelope"
            continue
        end
        state=frame(c,ds,cases,models,vendor,gb);
        for delta=[0 -15 15 -30 30]
            row=evaluate(state,c,mask,delta,crit);
            if delta==0
                assert(row(6)<=crit && row(7)>crit)
            end
            n=n+1;
            rows(n,:)=[row add];
        end
    end
end
assert(n==300)
writetable(array2table(rows,'VariableNames',[names {'Additional'}]),...
    fullfile(outDir,'nominal_extension.csv'))

% Reproject the fixed moment vectors where the common upper bound is inconclusive.
idx=find(rows(:,6)<=crit & rows(:,7)>crit & rows(:,10)<=crit & rows(:,15)>crit);
assert(numel(idx)==6 && all(rows(idx,3)==90) && all(rows(idx,16)==0))
angles=0:2.5:87.5;
projections=zeros(numel(idx)*numel(angles),20);
n=0;
for h=idx'
    c=rows(h,1);
    mask=rows(h,2);
    ds=designs(designs.CaseIndex==c & designs.Mask==mask,:);
    state=frame(c,ds,cases,models,vendor,gb);
    [I,K,~,k,elem,loadid]=harmonics(state.P,state.C,state.lm,state.id,0);
    for angle=angles
        [U,V]=project(I,K,angle);
        [lo,hi,ix,theta,w]=max_endpoint(U,V,k,crit,NaN);
        assert(lo<=rows(h,15) && (hi<=crit || lo>crit))
        if angle==0
            assert(lo<=rows(h,10) && hi>=rows(h,9))
        end
        n=n+1;
        projections(n,:)=[c mask 90 angle lo hi elem(ix) loadid(ix) rad2deg(theta) ...
            w.beta w.p w.m w.rho w.a2 w.b2 w.a3 w.b3 w.r2 w.r3 double(hi<=crit)];
    end
end
pr=array2table(projections,'VariableNames',{'Case','Mask','Phase','AxisRotation_deg',...
   'Lower','Upper','Member','LoadRow','ForceDirection_deg','BetaAtWitness',...
   'CompressionRatio','MomentRatio','EulerRatio','MI2','MJ2','MI3','MJ3',...
   'EndRatio2','EndRatio3','GradientPass'});
writetable(pr,fullfile(outDir,'axis_projections.csv'))
end

function [Y,Z]=project(I,K,omega)
% Resolve the fixed end moments along axes rotated by omega.
% Member coordinates, releases and equilibrium are unchanged.
T=[cosd(omega) -sind(omega);sind(omega) cosd(omega)];
Y=I; Z=K;
for j=[2 5 8]
    Y(:,j:j+1)=I(:,j:j+1)*T;
    Z(:,j:j+1)=K(:,j:j+1)*T;
end
end

function state=frame(c,ds,cases,models,vendor,gb)
file=models(strcmp({models.CaseName},cases.CaseName(cases.CaseIndex==c))).InputPath;
raw=load(fullfile(vendor,file),'model','cfg','sections');
[state.lm,state.id]=unique(raw.cfg.Load.Matrix,'rows','stable');
idx=str2double(split(ds.SectionIDs,';'));
[state.P,state.C,meta]=solve_frame(raw.model,raw.cfg,raw.sections(idx,:),gb);
assert(meta.loadResidual<1e-8 && abs(meta.mass-ds.Mass_kg)<1e-5 && numel(state.id)==14)
state.mass=meta.mass;
end

function row=evaluate(s,c,mask,delta,crit)
[I,K,Q,k,elem,loadid]=harmonics(s.P,s.C,s.lm,s.id,delta);
[jl,ju]=envelope(I,K,Q,k,false,2e-8);
[rl,ru]=max_endpoint(I,K,k,crit,1);
[gl,gu,ix,~,w]=max_endpoint(I,K,k,crit,NaN);
[al,au]=max_endpoint(I,K,k,crit,-1);
assert((gu<=crit || gl>crit) && (ju<=crit || jl>crit) && (ru<=crit || rl>crit))
assert(gl<=au && gl<=ru)
row=[c mask 90+delta s.mass jl ju rl ru gl gu elem(ix) loadid(ix) w.beta al au];
end

function [lo,hi,bestix,besttheta,out]=max_endpoint(I,K,k,crit,beta)
% beta >= 0 finite = constant, NaN = gradient, Inf = reciprocal capacity,
% beta = -1 = upper envelope uniform in the coordinate axes.
% Columns in I, K: (p,M2,M3) for each of 1, cos(theta), sin(theta).
eta=1e-11; tol=5e-9;
norm2=@(x) sqrt(sum(x.^2,2));
an=max(norm2(I(:,[4 7])),norm2(K(:,[4 7])));
am=max(norm2(I(:,[5 6 8 9])),norm2(K(:,[5 6 8 9])));
n=max([zeros(size(k)),I(:,1)+norm2(I(:,[4 7])),K(:,1)+norm2(K(:,[4 7]))],[],2);
m=max(norm2(I(:,2:3))+norm2(I(:,[5 6 8 9])),norm2(K(:,2:3))+norm2(K(:,[5 6 8 9])));
assert(all(k.*n<.88))
if isinf(beta), assert(all(n<crit)), end
if isinf(beta)
    coarse=m./((crit-n).*(1-k.*n));
else
    coarse=n+m./(1-k.*n);
end
idx=(1:numel(k))'; lo=-inf;
for t0=(0:7)*(pi/4)
    vals=point(I,K,k,idx,t0,crit,beta); [best,j]=max(vals);
    if best>lo,lo=best;bestix=j;besttheta=t0;end
end
id=find(coarse>=lo-eta);
nt=16; f=repmat(id,nt,1); t=repelem((0:nt-1)'*(2*pi/nt),numel(id));
w=2*pi/nt;
for level=1:70
    ff=[f;f]; tt=[t;t+w];
    [vals,A,B]=point(I,K,k,ff,tt,crit,beta);
    [best,j]=max(vals);
    if best>lo,lo=best;bestix=ff(j);besttheta=tt(j);end
    T=max(reshape(vals,numel(f),[]),[],2);
    e=w^2/8; ep=an(f)*e; em=am(f)*e;
    D=1-k(f).*n(f);
    if isinf(beta)
        err=em+T.*((1+crit*k(f)).*ep+k(f).*(an(f)*w).^2/4);
        upper=T+err./((crit-n(f)).*D);
    elseif beta>=0
        err=beta*em+(1+T.*k(f)).*ep+k(f).*(an(f)*w).^2/4;
        upper=T+err./D;
    else
        % The two axes use independent ratios inside the same angular cell.
        N=numel(f);
        L=min(A(1:N,:),A(N+1:end,:))-[ep em em]-eta;
        H=max(A(1:N,:),A(N+1:end,:))+[ep em em]+eta;
        V=min(B(1:N,:),B(N+1:end,:))-[ep em em]-eta;
        W=max(B(1:N,:),B(N+1:end,:))+[ep em em]+eta;
        pmin=max(0,max(L(:,1),V(:,1)));
        pmax=min(n(f),max(0,max(H(:,1),W(:,1))));
        r=ratio_upper(L(:,2:3),H(:,2:3),V(:,2:3),W(:,2:3));
        factor=prod(1-.35*sqrt(k(f).*pmin/.88).*(1-r),2);
        mag=max(norm2(A(:,2:3)),norm2(B(:,2:3)));
        mom=max(mag(1:N),mag(N+1:end))+em;
        if isnan(beta)
            upper=pmax+factor.*mom./(1-k(f).*pmax);
        else
            diffmin=norm2(max(0,max(V(:,2:3)-H(:,2:3),L(:,2:3)-W(:,2:3))));
            upper=pmax+(mom-.35*sqrt(k(f).*pmin/.88).*diffmin)./(1-k(f).*pmax);
        end
    end
    hi=max(lo,max(upper))+eta;
    if hi-lo+eta<tol
        [~,A,B,p,m,rho,b,r2,r3]=point(I,K,k,bestix,besttheta,crit,beta);
        out=struct('p',p,'m',m,'rho',rho,'beta',b,'r2',r2,'r3',r3,...
            'a2',A(2),'b2',B(2),'a3',A(3),'b3',B(3));
        lo=lo-eta;
        return
    end
    keep=upper>=lo-eta;
    w=w/2;t=[t(keep);t(keep)+w];f=[f(keep);f(keep)];
    assert(~isempty(f) && numel(f)<3e6,'Angular subdivision limit reached')
end
error('Excessive angular depth')
end

function r=ratio_upper(a,b,c,d)
% Upper bound on the signed smaller-to-larger ratio over [a,b] x [c,d].
% Crossing the line x=y permits ratio 1. Otherwise the largest ratio
% occurs at a rectangle corner (x=-y gives a minimum).
r=max(max(ratio(a,c),ratio(a,d)),max(ratio(b,c),ratio(b,d)));
r((b>=c)&(d>=a))=1;
end

function r=ratio(a,b)
% With no bending at either end on this axis, use a unit axis factor.
r=ones(size(a));
q=abs(a)>abs(b); r(q)=b(q)./a(q);
q=~q & b~=0; r(q)=a(q)./b(q);
end

function [y,a,b,p,m,rho,be,r2,r3]=point(I,K,k,f,t,crit,beta)
x=cos(t);z=sin(t);
a=I(f,1:3)+x.*I(f,4:6)+z.*I(f,7:9);
b=K(f,1:3)+x.*K(f,4:6)+z.*K(f,7:9);
p=max(0,max(a(:,1),b(:,1)));
m=max(hypot(a(:,2),a(:,3)),hypot(b(:,2),b(:,3)));
rho=k(f).*p/.88;
r2=ratio(a(:,2),b(:,2));
r3=ratio(a(:,3),b(:,3));
if isnan(beta)
    be=(1-.35*sqrt(rho).*(1-r2)).*(1-.35*sqrt(rho).*(1-r3));
elseif beta==-1
    be=1-.35*sqrt(rho).*hypot(a(:,2)-b(:,2),a(:,3)-b(:,3))./max(realmin,m);
else
    be=beta;
end
if isinf(beta)
    y=m./((1-k(f).*p).*(crit-p));
else
    y=p+be.*m./(1-k(f).*p);
end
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
        a=spatial_point(I,K,Q,k,idx,p+t0,p+s0,ends); [best,j]=max(a);
        if best>lo,lo=best;pt=[idx(j) t0 s0];end
    end
end
id=find(coarse>=lo-1e-11);
nt=16; f=repmat(id,nt,1); t=repelem((0:nt-1)'*(2*pi/nt),numel(id));
s=zeros(size(f)); w=s+2*pi/nt; h=s+double(~ends); eta=1e-11;
for level=1:80
    tt=[t;t+w];ss=[s;s];ff=[f;f];
    if ~ends,tt=[tt;tt]; ss=[ss;ss+[h;h]]; ff=[ff;ff]; end
    vals=spatial_point(I,K,Q,k,ff,tt,ss,ends);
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

function y=spatial_point(I,K,Q,k,f,t,s,ends)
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
