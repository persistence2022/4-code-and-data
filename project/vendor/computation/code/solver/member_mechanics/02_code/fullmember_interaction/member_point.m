function [values,column,member]=member_point(h,theta,s)
[a,c,d]=member_action_coefficients(h,s);actions=a+c*cos(theta)+d*sin(theta);
v=member_point_metrics(actions(1,:),actions(2,:),actions(3,:),h);
[values(1),column(1)]=max(v.Strength);[values(2),column(2)]=max(v.Stability);
if isfinite(h.TopDisplacementLimit)
    top=h.Top0+h.Topc*cos(theta)+h.Tops*sin(theta);
    [values(3),column(3)]=max(hypot(top(1,:),top(2,:))/h.TopDisplacementLimit);
else,values(3)=0;column(3)=1;end
if nargout>2
    n=h.NumberOfElements;
    member=[max(reshape(v.Strength,n,[]),[],2),max(reshape(v.Stability,n,[]),[],2)];
end
end
