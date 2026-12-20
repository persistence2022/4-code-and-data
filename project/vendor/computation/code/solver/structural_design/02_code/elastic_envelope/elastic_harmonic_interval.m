function [lo,hi]=elastic_harmonic_interval(a,c,d,left,right)
assert(right>=left&&right-left<=2*pi+1e-12);
x=a+c*cos(left)+d*sin(left);y=a+c*cos(right)+d*sin(right);
lo=min(x,y);hi=max(x,y);phase=atan2(d,c);amp=hypot(c,d);
maxAt=phase+2*pi*ceil((left-phase)/(2*pi));
minAt=phase+pi+2*pi*ceil((left-phase-pi)/(2*pi));
ii=maxAt<=right;hi(ii)=max(hi(ii),a(ii)+amp(ii));
ii=minAt<=right;lo(ii)=min(lo(ii),a(ii)-amp(ii));
end
