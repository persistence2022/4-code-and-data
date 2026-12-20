function [a,c,d]=member_action_coefficients(h,s)
a=(1-s)*h.ActionI0+s*h.ActionJ0+h.SpatialQuadratic*s*(1-s);
c=(1-s)*h.ActionIc+s*h.ActionJc;
d=(1-s)*h.ActionIs+s*h.ActionJs;
end
