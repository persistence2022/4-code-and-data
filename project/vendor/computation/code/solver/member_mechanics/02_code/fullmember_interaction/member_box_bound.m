function [upper,groupUpper]=member_box_bound(h,ta,tb,sa,sb,options)
assert(all(isfinite([ta tb sa sb]))&&tb>=ta&&tb-ta<=2*pi+1e-12 ...
    &&sa>=0&&sb<=1&&sb>=sa,'interaction:BoxDomain','Invalid theta/s box domain.');
[a0,c0,d0]=member_action_coefficients(h,sa);
[a2,c2,d2]=member_action_coefficients(h,sb);
aa=cat(3,a0,(a0+a2+h.SpatialQuadratic*(sb-sa)^2)/2,a2);
cc=cat(3,c0,(c0+c2)/2,c2);dd=cat(3,d0,(d0+d2)/2,d2);
su=zeros(1,size(a0,2));pu=su;bu=su;
bControl=zeros(3,size(a0,2));pControl=bControl;
loss=2*sin((tb-ta)/4)^2;
for j=1:3
    a=aa(:,:,j);c=cc(:,:,j);d=dd(:,:,j);
    [lo,hi]=direction_harmonic_interval(a,c,d,ta,tb);ab=max(abs(lo),abs(hi));
    b=hypot(ab(2,:),ab(3,:));
    endpointA=a+c*cos(ta)+d*sin(ta);endpointB=a+c*cos(tb)+d*sin(tb);
    amplitudeB=sqrt(sum(c(2:3,:).^2+d(2:3,:).^2,1));
    b=min(b,max(hypot(endpointA(2,:),endpointA(3,:)),hypot(endpointB(2,:),endpointB(3,:)))+amplitudeB*loss);
    strength=ab(1,:)./h.AxialScale+b./h.BendingScale;
    seA=abs(endpointA(1,:))./h.AxialScale+hypot(endpointA(2,:),endpointA(3,:))./h.BendingScale;
    seB=abs(endpointB(1,:))./h.AxialScale+hypot(endpointB(2,:),endpointB(3,:))./h.BendingScale;
    amplitudeS=hypot(c(1,:),d(1,:))./h.AxialScale+amplitudeB./h.BendingScale;
    strength=min(strength,max(seA,seB)+amplitudeS*loss);
    bControl(j,:)=b;pControl(j,:)=max(0,-lo(1,:));
    su=max(su,strength);pu=max(pu,max(0,-lo(1,:)));bu=max(bu,b);
end
st=pu./(h.Phi.*h.AxialScale)+bu./(h.BendingScale.*max(1-.88*pu./h.NEuler,h.EulerDenominatorFloor));
st(pu>=h.NEuler)=inf;
st=min(st,member_rational_guard_upper(pControl(1,:),pControl(3,:),bControl,h));
if isfinite(h.TopDisplacementLimit)
    [lo,hi]=direction_harmonic_interval(h.Top0,h.Topc,h.Tops,ta,tb);ab=max(abs(lo),abs(hi));
    drift=max(hypot(ab(1,:),ab(2,:)))/h.TopDisplacementLimit;
    ea=h.Top0+h.Topc*cos(ta)+h.Tops*sin(ta);eb=h.Top0+h.Topc*cos(tb)+h.Tops*sin(tb);
    amp=max(sqrt(sum(h.Topc.^2+h.Tops.^2,1)))/h.TopDisplacementLimit;
    drift=min(drift,max([hypot(ea(1,:),ea(2,:)),hypot(eb(1,:),eb(2,:))])/h.TopDisplacementLimit+amp*loss);
else,drift=0;end
su=su+options.NumericMargin*(1+abs(su));finite=isfinite(st);
st(finite)=st(finite)+options.NumericMargin*(1+abs(st(finite)));
upper=[max(su),max(st),drift+options.NumericMargin*(1+abs(drift))];
if nargout>1
    n=h.NumberOfElements;
    memberS=max(reshape(su,n,[]),[],2);memberB=max(reshape(st,n,[]),[],2);
    groupUpper=[accumarray(h.GroupID,memberS,[h.NumberOfGroups,1],@max,0), ...
        accumarray(h.GroupID,memberB,[h.NumberOfGroups,1],@max,0)];
end
end
