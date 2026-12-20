function bounds = direction_direction_amplitude_bounds(h)
axial = max(hypot(h.Pc([1,7],:),h.Ps([1,7],:)),[],1);
momentI = sqrt(sum(h.Pc([5,6],:).^2+h.Ps([5,6],:).^2,1));
momentJ = sqrt(sum(h.Pc([11,12],:).^2+h.Ps([11,12],:).^2,1));
bounds.StrengthByColumn = (axial./h.Area+max(momentI,momentJ)./h.W) ...
    ./h.FDesign/h.UtilizationTarget;
bounds.MaximumStrength = max(bounds.StrengthByColumn);
if isfinite(h.TopDisplacementLimit)
    bounds.DriftByCase = sqrt(sum(h.Topc.^2+h.Tops.^2,1))/h.TopDisplacementLimit;
    bounds.MaximumDrift = max(bounds.DriftByCase);
else
    bounds.DriftByCase = zeros(1,size(h.Topc,2));
    bounds.MaximumDrift = 0;
end
end
