function [values,p,b,nend,mend]=endpoint_point(h,theta)
a=h.ActionI0+h.ActionIc*cos(theta)+h.ActionIs*sin(theta);
z=h.ActionJ0+h.ActionJc*cos(theta)+h.ActionJs*sin(theta);
assert(all(isfinite(a),'all')&&all(isfinite(z),'all'),'endpoint:NonfiniteActions','Recovered end actions must remain finite.');
[p,nend]=max([zeros(1,size(a,2));-a(1,:);-z(1,:)],[],1);nend=nend-1;
[b,mend]=max([hypot(a(2,:),a(3,:));hypot(z(2,:),z(3,:))],[],1);
values=p./(h.Phi.*h.AxialScale)+b./(h.BendingScale.*(1-.88*p./h.NEuler));
values(p>=h.NEuler)=inf;
assert(~any(isnan(values))&&all(values>=0),'endpoint:InvalidPoint','Point indicators must be nonnegative and contain no NaN.');
assert(all(isfinite(values(p<h.NEuler))),'endpoint:ArithmeticOverflow','Finite-Euler-domain point evaluation overflowed.');
end
