function [a,c,d]=elastic_coefficients(e,s)
a=(1-s)*e.I0+s*e.J0+e.Q*s*(1-s);
c=(1-s)*e.Ic+s*e.Jc;d=(1-s)*e.Is+s*e.Js;
end
