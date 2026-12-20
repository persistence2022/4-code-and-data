function [kCondensed, fCondensed, releaseData] = ...
    lt_condense_releases(kLocal, fLocal, releaseMask)
released = find(releaseMask(:).');
retained = setdiff(1:12, released, 'stable');
releaseData.Released = released;
releaseData.Retained = retained;
releaseData.Khh = zeros(0, 0);
releaseData.Khr = zeros(0, numel(retained));
releaseData.Fh = zeros(0, 1);
if isempty(released)
    kCondensed = kLocal;
    fCondensed = fLocal;
    return;
end
Krr = kLocal(retained, retained);
Krh = kLocal(retained, released);
Khr = kLocal(released, retained);
Khh = kLocal(released, released);
fr = fLocal(retained);
fh = fLocal(released);
if rcond(Khh) < 1e-12
    inverseKhh = pinv(Khh, 1e-12);
else
    inverseKhh = Khh \ eye(size(Khh));
end
kReduced = Krr - Krh * inverseKhh * Khr;
fReduced = fr - Krh * inverseKhh * fh;
kCondensed = zeros(12, 12);
fCondensed = zeros(12, 1);
kCondensed(retained, retained) = kReduced;
fCondensed(retained) = fReduced;
kCondensed = 0.5 * (kCondensed + kCondensed.');
releaseData.Khh = Khh;
releaseData.Khr = Khr;
releaseData.Fh = fh;
end
