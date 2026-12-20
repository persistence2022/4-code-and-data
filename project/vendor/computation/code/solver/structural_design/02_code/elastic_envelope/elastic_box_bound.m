function [upper,groups,member]=elastic_box_bound(e,b,numericMargin)
ta=b(1);tb=b(2);sa=b(3);sb=b(4);
assert(all(isfinite(b))&&tb>=ta&&tb-ta<=2*pi+1e-12&&sa>=0&&sb<=1&&sb>=sa);
[a0,c0,d0]=elastic_coefficients(e,sa);[a2,c2,d2]=elastic_coefficients(e,sb);
aa=cat(3,a0,(a0+a2+e.Q*(sb-sa)^2)/2,a2);
cc=cat(3,c0,(c0+c2)/2,c2);dd=cat(3,d0,(d0+d2)/2,d2);
u=zeros(1,size(a0,2));loss=2*sin((tb-ta)/4)^2;
for k=1:3
 a=aa(:,:,k);c=cc(:,:,k);d=dd(:,:,k);
 [lo,hi]=elastic_harmonic_interval(a,c,d,ta,tb);
 componentUpper=elastic_metric(e,max(abs(lo),abs(hi)));
 endpointUpper=max(elastic_metric(e,a+c*cos(ta)+d*sin(ta)),elastic_metric(e,a+c*cos(tb)+d*sin(tb)));
 ampNormal=hypot(c(1,:),d(1,:)).*e.InvA+sqrt(sum(c(5:6,:).^2+d(5:6,:).^2,1)).*e.InvW;
 ampShear=hypot(c(4,:),d(4,:)).*e.TorsionScale+sqrt(sum(c(2:3,:).^2+d(2:3,:).^2,1)).*e.ShearScale;
 amplitude=hypot(ampNormal,sqrt(3)*ampShear).*e.InvResistance;
 u=max(u,min(componentUpper,endpointUpper+amplitude*loss));
end
u=u+numericMargin*(1+abs(u));upper=max(u);
member=max(reshape(u,e.NumberOfElements,[]),[],2);
groups=accumarray(e.GroupID,member,[e.NumberOfGroups,1],@max,0);
end
