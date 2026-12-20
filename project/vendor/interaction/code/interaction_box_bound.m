function [upper,groupUpper]=interaction_box_bound(h,ta,tb,sa,sb,options,method)
if strcmp(method,'BR'),[upper,groupUpper]=member_box_bound(h,ta,tb,sa,sb,options);return;end
if strcmp(method,'BS'),[upper,groupUpper]=interaction_bs_bound(h,ta,tb,sa,sb,options);return;end
assert(any(strcmp(method,{'AT','FT'})));
[a0,c0,d0]=member_action_coefficients(h,sa);[a1,c1,d1]=member_action_coefficients(h,sb);
Q=h.SpatialQuadratic*(sb-sa)^2;knots=[0 .25 .75 1];lift=[0 .25 .25 0];
ns=size(a0,2);bs=zeros(4,ns);ps=bs;su=zeros(1,ns);loss=2*sin((tb-ta)/4)^2;
for j=1:4
 u=knots(j);a=a0+(a1-a0)*u;c=c0+(c1-c0)*u;d=d0+(d1-d0)*u;
 ampB=sqrt(sum(c(2:3,:).^2+d(2:3,:).^2,1));
 ampS=hypot(c(1,:),d(1,:))./h.AxialScale+ampB./h.BendingScale;
 if lift(j)==0,sides=0;else,sides=0:1;end
 for side=sides
  v=a+side*lift(j)*Q;
  [lo,hi]=direction_harmonic_interval(v,c,d,ta,tb);ab=max(abs(lo),abs(hi));
  ea=v+c*cos(ta)+d*sin(ta);eb=v+c*cos(tb)+d*sin(tb);
  b=min(hypot(ab(2,:),ab(3,:)),max(hypot(ea(2,:),ea(3,:)),hypot(eb(2,:),eb(3,:)))+ampB*loss);
  seA=abs(ea(1,:))./h.AxialScale+hypot(ea(2,:),ea(3,:))./h.BendingScale;
  seB=abs(eb(1,:))./h.AxialScale+hypot(eb(2,:),eb(3,:))./h.BendingScale;
  strength=min(ab(1,:)./h.AxialScale+b./h.BendingScale,max(seA,seB)+ampS*loss);
  bs(j,:)=max(bs(j,:),b);ps(j,:)=max(ps(j,:),max(0,-lo(1,:)));su=max(su,strength);
 end
end
st=zeros(1,ns);
for j=1:3
 b=[bs(j,:);(bs(j,:)+bs(j+1,:))/2;bs(j+1,:)];
 st=max(st,member_rational_guard_upper(ps(j,:),ps(j+1,:),b,h));
end
if isfinite(h.TopDisplacementLimit)
 [lo,hi]=direction_harmonic_interval(h.Top0,h.Topc,h.Tops,ta,tb);ab=max(abs(lo),abs(hi));
 drift=max(hypot(ab(1,:),ab(2,:)))/h.TopDisplacementLimit;
 ea=h.Top0+h.Topc*cos(ta)+h.Tops*sin(ta);eb=h.Top0+h.Topc*cos(tb)+h.Tops*sin(tb);
 amp=max(sqrt(sum(h.Topc.^2+h.Tops.^2,1)))/h.TopDisplacementLimit;
 drift=min(drift,max([hypot(ea(1,:),ea(2,:)),hypot(eb(1,:),eb(2,:))])/h.TopDisplacementLimit+amp*loss);
else,drift=0;end
su=su+options.NumericMargin*(1+abs(su));finite=isfinite(st);st(finite)=st(finite)+options.NumericMargin*(1+abs(st(finite)));
upper=[max(su),max(st),drift+options.NumericMargin*(1+abs(drift))];
n=h.NumberOfElements;memberS=max(reshape(su,n,[]),[],2);memberB=max(reshape(st,n,[]),[],2);
groupUpper=[accumarray(h.GroupID,memberS,[h.NumberOfGroups 1],@max,0),accumarray(h.GroupID,memberB,[h.NumberOfGroups 1],@max,0)];
end
