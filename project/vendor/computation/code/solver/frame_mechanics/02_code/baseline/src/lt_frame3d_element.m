function element = lt_frame3d_element(xi, xj, section, material, ...
    releaseMask)
delta = xj(:) - xi(:);
L = norm(delta);
R = lt_rotation_matrix(xi, xj);
T = blkdiag(R, R, R, R);
kLocal = lt_frame3d_local(material.E, material.G, ...
    section.Area_mm2, section.I_mm4, section.I_mm4, ...
    section.J_mm4, L);
weightDensity = material.Density * material.Gravity;
qGlobal = [0; 0; -weightDensity * section.Area_mm2];
qLocal = R * qGlobal;
fGravityLocal = lt_consistent_line_load(qLocal, L);
[kReleased, fReleased, releaseData] = ...
    lt_condense_releases(kLocal, fGravityLocal, releaseMask);
element.Length = L;
element.R = R;
element.T = T;
element.KLocal = kLocal;
element.FGravityLocal = fGravityLocal;
element.KGlobal = T.' * kReleased * T;
element.FGravityGlobal = T.' * fReleased;
element.ReleaseData = releaseData;
end
