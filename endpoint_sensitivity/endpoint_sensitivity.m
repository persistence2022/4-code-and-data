function endpoint_sensitivity(dataRoot,outDir)
% Continuous-direction reanalysis after changing the endpoint moment factor.
if nargin<1, dataRoot=fileparts(fileparts(mfilename('fullpath'))); end
if nargin<2, outDir=tempname; end
assert(~isfolder(outDir),'Choose a new output directory.'); mkdir(outDir)
vendor=fullfile(dataRoot,'project','vendor','computation');
dsg=fullfile(dataRoot,'results','design');
cases=readtable(fullfile(dsg,'paired_a10_a11_gain10.csv'),TextType="string");
sections=readtable(fullfile(dsg,'group_geometry_and_mass.csv'),TextType="string");
returns=readtable(fullfile(dataRoot,'results','combinations','returned_decisions.csv'),TextType="string");
fixed=readtable(fullfile(dataRoot,'results','structural_contrasts','fixed_designs.csv'),TextType="string");
models=jsondecode(fileread(fullfile(vendor,'config','prepared_models.json')));
gb=readtable(fullfile(vendor,'code','solver','structural_design','02_code','code_consistency','gb50017_table_D_ab.csv'),TextType="string");
gb=gb(gb.Curve=="b",:);
assert(height(cases)==10 && all(cases.Transition=="gained_pass"))
assert(height(fixed)==139 && numel(unique(fixed.PhysicalIndex))==139)
rows={}; limits={}; pool={}; axes={}; projections={}; crit=1+1e-8;
for j=1:height(fixed)
    c=fixed.Geometry(j); index=fixed.PhysicalIndex(j);
    ref=returns(returns.PhysicalIndex==index,:);
    arms=unique(ref.Arm);
    assert(all(ref.CaseIndex==c) && height(ref)==9*numel(arms))
    jr=ref(ref.Constraint=="Stability",:);
    rr=ref(ref.Constraint=="MemberEndStabilityEnvelope",:);
    other=ref(~ismember(ref.Constraint,["Stability" "MemberEndStabilityEnvelope"]),:);
    assert(all(jr.FinalStatus==fixed.Spatial(j)) && all(rr.FinalStatus==fixed.Endpoint(j)))
    assert((fixed.OtherSeven(j)=="pass")==all(other.FinalStatus=="pass"))
    if fixed.OtherSeven(j)~="pass", continue, end
    s=sortrows(sections(sections.CaseIndex==c & sections.Arm==arms(1),:),'GroupID');
    for ar=arms'
        z=sortrows(sections(sections.CaseIndex==c & sections.Arm==ar,:),'GroupID');
        assert(isequal(s.SectionID,z.SectionID))
    end
    file=models(strcmp({models.CaseName},s.CaseName(1))).InputPath;
    raw=load(fullfile(vendor,file),'model','cfg','sections');
    [lm,id]=unique(raw.cfg.Load.Matrix,'rows','stable');
    assert(numel(id)==14 && isequal(id(:)',setdiff(1:16,[5,13])))
    assert(all(s.GroupID==(1:height(raw.model.Groups))'))
    sec=raw.sections(s.SectionID,:);
    assert(isequal(sec.D_mm,s.Diameter_mm) && isequal(sec.T_mm,s.Thickness_mm))
    [basis,coefficients,meta]=solve_frame(raw.model,raw.cfg,sec,gb);
    assert(meta.loadResidual<1e-8)
    [I,K,Q,k,elem,loadid]=harmonics(basis,coefficients,lm,id,0);
    % A violation of the Euler-domain condition rejects all three checks.
    left=I(:,1)+hypot(I(:,4),I(:,7));
    right=K(:,1)+hypot(K(:,4),K(:,7));
    [peak,ii]=max(k.*max(0,max(left,right))/.88);
    if peak>=1
        assert(all(isinf(jr.FinalUpper) & isinf(rr.FinalUpper)))
        assert(fixed.Spatial(j)=="violation" && fixed.Endpoint(j)=="violation")
        assert(~ismember(c,cases.CaseIndex) || ~any(ismember(arms,["a10" "a11"])))
        z=I(ii,:);if right(ii)>left(ii),z=K(ii,:);end
        theta=mod(atan2d(z(7),z(4)),360);
        em=elem(ii);ld=loadid(ii);
        pool(end+1,:)={c,index,strjoin(arms," "),strjoin(string(s.SectionID),";"),numel(elem),peak,...
            Inf,Inf,em,ld,Inf,Inf,em,ld,theta,Inf,Inf,em,ld,theta,NaN,0,0,0};
        continue
    end
    [jl,ju,jpoint,rhoMax]=envelope(I,K,Q,k,false,2e-8);
    [rl,ru,rpoint,rtheta]=max_endpoint(I,K,k,crit,1);
    [gl,gu,gpoint,gtheta,gw]=max_endpoint(I,K,k,crit,NaN);
    assert(all(jl<=jr.FinalUpper & ju>=jr.FinalLower & rl<=rr.FinalUpper & ru>=rr.FinalLower))
    assert(ju<=crit || jl>crit)
    assert(ru<=crit || rl>crit)
    assert(gu<=crit || gl>crit)
    assert((ju<=crit)==(fixed.Spatial(j)=="pass"))
    assert((ru<=crit)==(fixed.Endpoint(j)=="pass"))
    assert(gl<=ru)
    [ul,uu,upoint,utheta,uw]=max_endpoint(I,K,k,crit,-1);
    assert(gl<=uu && ul<=ru)
    lower=all_axes_lower(I,K,k);
    assert(lower<=gu)
    axes(end+1,:)={c,index,lower,ul,uu,elem(upoint),loadid(upoint),rad2deg(utheta),uw.p,uw.m,uw.rho,uw.a2,uw.b2,uw.a3,uw.b3};
    for angle=[22.5 45]
        [U,V]=project(I,K,angle);
        [al,au,ix,theta,aw]=max_endpoint(U,V,k,crit,NaN);
        assert(al<=uu && lower<=au)
        assert(au<=crit || al>crit)
        projections(end+1,:)={c,index,angle,al,au,elem(ix),loadid(ix),rad2deg(theta),aw.beta,aw.p,aw.m,aw.rho,aw.a2,aw.b2,aw.a3,aw.b3,aw.r2,aw.r3};
    end
    pool(end+1,:)={c,index,strjoin(arms," "),strjoin(string(s.SectionID),";"),numel(elem),rhoMax,...
        jl,ju,elem(jpoint(1)),loadid(jpoint(1)),rl,ru,elem(rpoint),loadid(rpoint),rad2deg(rtheta),...
        gl,gu,elem(gpoint),loadid(gpoint),rad2deg(gtheta),gw.beta,double(ju<=crit),double(ru<=crit),double(gu<=crit)};
    fprintf('Case %d design %d: J %.7f R %.7f gradient %.7f\n',c,index,jl,rl,gl)
    if ~ismember(c,cases.CaseIndex), continue, end
    for arm=intersect(arms,["a10";"a11"])'
        for beta=[1 .99 .98 .95 .9 NaN Inf]
            [lo,hi,ix,theta,out]=max_endpoint(I,K,k,crit,beta);
            member=elem(ix); group=raw.model.Elements.GroupID(member); loadrow=loadid(ix);
            if isinf(beta)
                % The search maximizes the reciprocal of the critical coefficient.
                assert(lo>0 && (1/lo-1/hi)<2e-8)
                limits(end+1,:)={c,arm,numel(elem),1/hi,1/lo,member,group,loadrow,rad2deg(theta),out.p,out.m,out.rho};
                continue
            end
            if beta==1,assert(lo==rl && hi==ru),end
            if isnan(beta),assert(lo==gl && hi==gu),end
            assert(hi<=crit || lo>crit)
            if hi<=crit, status="pass"; else, status="exceeds"; end
            if isnan(beta), method="gradient"; else, method="uniform"; end
            rows(end+1,:)={c,arm,method,out.beta,lo,hi,status,member,group,loadrow,rad2deg(theta),...
                out.p,out.m,out.rho,out.a2,out.b2,out.a3,out.b3,out.r2,out.r3};
        end
    end
end
assert(height(pool)==125 && height(limits)==20 && height(rows)==120)
designs=cell2table(pool,'VariableNames',{'Case','PhysicalIndex','Arms','SectionIDs','Fields','PeakEulerRatio',...
    'JLower','JUpper','JMember','JLoadRow','RLower','RUpper','RMember','RLoadRow','RAngle_deg',...
    'GradientLower','GradientUpper','GradientMember','GradientLoadRow','GradientAngle_deg','BetaAtWitness','JPass','RPass','GradientPass'});
writetable(designs,fullfile(outDir,'fixed_designs.csv'))
out=cell2table(rows,'VariableNames',{'Case','Arm','Rule','BetaAtWitness','Lower','Upper','Status','Member','Group','LoadRow',...
    'ForceDirection_deg','CompressionRatio','MomentRatio','EulerRatio','MI2','MJ2','MI3','MJ3','EndRatio2','EndRatio3'});
lim=cell2table(limits,'VariableNames',{'Case','Arm','Fields','BetaCritLower','BetaCritUpper','Member','Group','LoadRow',...
    'ForceDirection_deg','CompressionRatio','MomentRatio','EulerRatio'});
writetable(out,fullfile(outDir,'endpoint_envelopes.csv'))
writetable(lim,fullfile(outDir,'critical_coefficients.csv'))
ax=cell2table(axes,'VariableNames',{'Case','PhysicalIndex','LowerAllAxes','UpperEnvelopeLower','UpperEnvelopeUpper',...
    'Member','LoadRow','ForceDirection_deg','CompressionRatio','MomentRatio','EulerRatio','MI2','MJ2','MI3','MJ3'});
pr=cell2table(projections,'VariableNames',{'Case','PhysicalIndex','AxisRotation_deg','Lower','Upper','Member','LoadRow',...
    'ForceDirection_deg','BetaAtWitness','CompressionRatio','MomentRatio','EulerRatio','MI2','MJ2','MI3','MJ3','EndRatio2','EndRatio3'});
writetable(ax,fullfile(outDir,'axis_bounds.csv'))
writetable(pr,fullfile(outDir,'axis_projections.csv'))
fprintf('Output directory: %s\n',outDir)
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

function lower=all_axes_lower(I,K,k)
% A violation witness for every choice of local transverse axes.
% Each axis factor is at least 1 - 0.70*sqrt(rho).
idx=(1:numel(k))';lower=0;
for t0=(0:31)*(pi/16)
    [~,~,~,p,m,rho]=point(I,K,k,idx,t0,1,1);
    lower=max(lower,max(p+(1-.70*sqrt(rho)).^2.*m./(1-k.*p)));
end
lower=lower-1e-11;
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

