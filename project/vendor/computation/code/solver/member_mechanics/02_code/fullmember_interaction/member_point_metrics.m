function v=member_point_metrics(n,m2,m3,h)
p=max(0,-n);b=hypot(m2,m3);
v.Strength=abs(n)./h.AxialScale+b./h.BendingScale;
v.Stability=p./(h.Phi.*h.AxialScale)+b./(h.BendingScale.*max(1-.88*p./h.NEuler,h.EulerDenominatorFloor));
v.Stability(p>=h.NEuler)=inf;
end
