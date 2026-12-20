function upper=member_rational_guard_upper(p0,p1,b,h)
assert(h.EulerDenominatorFloor<=.12,'interaction:DenominatorFloor','This bound requires denominator floor <= 0.12.');
x0=p0./(h.Phi.*h.AxialScale);x1=(p1-p0)./(h.Phi.*h.AxialScale);
d0=1-.88*p0./h.NEuler;d1=-.88*(p1-p0)./h.NEuler;
b=b./h.BendingScale;b0=b(1,:);b1=2*(b(2,:)-b(1,:));b2=b(1,:)-2*b(2,:)+b(3,:);
qa=x1.*d1.^2+b2.*d1;
qb=2*x1.*d0.*d1+2*b2.*d0;
qc=x1.*d0.^2+b1.*d0-b0.*d1;
upper=max(value(0),value(1));
disc=qb.^2-4*qa.*qc;
quadratic=qa~=0 & disc>=0;linear=qa==0 & qb~=0;
signB=ones(size(qb));signB(qb<0)=-1;
z=-.5*(qb+signB.*sqrt(max(0,disc)));
r1=nan(size(p0));r2=r1;
r1(quadratic)=z(quadratic)./qa(quadratic);
safe=quadratic&z~=0;r2(safe)=qc(safe)./z(safe);
r1(linear)=-qc(linear)./qb(linear);
for r={r1,r2}
    u=r{1};valid=u>0&u<1&isfinite(u);u(~valid)=0;
    candidate=value(u);upper(valid)=max(upper(valid),candidate(valid));
end
upper(max(p0,p1)>=h.NEuler)=inf;
finite=isfinite(upper);upper(finite)=upper(finite)+1e-12*(1+abs(upper(finite)));
    function y=value(u)
        y=x0+x1.*u+(b0+b1.*u+b2.*u.^2)./(d0+d1.*u);
    end
end
