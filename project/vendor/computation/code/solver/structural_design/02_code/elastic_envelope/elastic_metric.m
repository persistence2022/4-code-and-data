function g=elastic_metric(e,a)
normal=abs(a(1,:)).*e.InvA+hypot(a(5,:),a(6,:)).*e.InvW;
shear=abs(a(4,:)).*e.TorsionScale+hypot(a(2,:),a(3,:)).*e.ShearScale;
g=hypot(normal,sqrt(3)*shear).*e.InvResistance;
end
