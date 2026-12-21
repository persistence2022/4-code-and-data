function [values,p,b,nend,mend]=endpoint_point(h,theta)
a=h.ActionI0+h.ActionIc*cos(theta)+h.ActionIs*sin(theta);
z=h.ActionJ0+h.ActionJc*cos(theta)+h.ActionJs*sin(theta);
[p,nend]=max([zeros(1,size(a,2));-a(1,:);-z(1,:)],[],1);nend=nend-1;
[b,mend]=max([hypot(a(2,:),a(3,:));hypot(z(2,:),z(3,:))],[],1);
r=signed_ratio(a(2:3,:),z(2:3,:));
beta=prod(1-.35*sqrt(min(1,p./h.NEuler)).*(1-r),1);
values=p./(h.Phi.*h.AxialScale)+beta.*b./(h.BendingScale.*(1-.88*p./h.NEuler));
values(p>=h.NEuler)=inf;
assert(~any(isnan(values))&&all(values>=0));
end
