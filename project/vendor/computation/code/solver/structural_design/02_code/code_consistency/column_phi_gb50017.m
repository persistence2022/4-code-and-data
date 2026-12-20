function phi=column_phi_gb50017(lambda,fy,E,curve)
validateattributes(lambda,{'double'},{'real','nonnegative','finite'});
validateattributes(fy,{'double'},{'real','positive','finite'});
validateattributes(E,{'double'},{'real','positive','finite'});
lb=lambda/pi.*sqrt(fy./E); a2=zeros(size(lb));a3=a2;
switch lower(string(curve))
 case "a",a1=.41;a2(:)=.986;a3(:)=.152;
 case "b",a1=.65;a2(:)=.965;a3(:)=.300;
 case "c",a1=.73;a2(:)=.906;a3(:)=.595;a2(lb>1.05)=1.216;a3(lb>1.05)=.302;
 case "d",a1=1.35;a2(:)=.868;a3(:)=.915;a2(lb>1.05)=1.375;a3(lb>1.05)=.432;
 otherwise,error('column:ColumnCurve','Explicit curve a/b/c/d required.');
end
phi=1-a1*lb.^2; idx=lb>.215;
z=a2(idx)+a3(idx).*lb(idx)+lb(idx).^2;
phi(idx)=2./(z+sqrt(z.^2-4*lb(idx).^2));
end
