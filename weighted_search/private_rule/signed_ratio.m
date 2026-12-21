function r=signed_ratio(a,b)
% Signed ratio of the smaller absolute end moment to the larger.
% A zero pair contributes a unit multiplier.
q=abs(a)>abs(b);
r=a./b; r(q)=b(q)./a(q);
r(a==0 & b==0)=1;
end
