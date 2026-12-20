function [lower,upper] = direction_harmonic_interval(a0,ac,as,left,right)
assert(isscalar(left)&&isscalar(right)&&isfinite(left)&&isfinite(right)&&right>=left);
r = hypot(ac,as); phase = atan2(as,ac);
first = a0+ac*cos(left)+as*sin(left);
last = a0+ac*cos(right)+as*sin(right);
lower = min(first,last); upper = max(first,last);
hasMaximum = ceil((left-phase)/(2*pi)) <= floor((right-phase)/(2*pi));
hasMinimum = ceil((left-phase-pi)/(2*pi)) <= floor((right-phase-pi)/(2*pi));
upper(hasMaximum) = a0(hasMaximum)+r(hasMaximum);
lower(hasMinimum) = a0(hasMinimum)-r(hasMinimum);
padding = 64*eps*(abs(a0)+abs(ac)+abs(as)+realmin);
lower = lower-padding; upper = upper+padding;
end
