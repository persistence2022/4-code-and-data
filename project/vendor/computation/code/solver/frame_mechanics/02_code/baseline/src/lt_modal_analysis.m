function modal = lt_modal_analysis(model, system, sections, sectionID, cfg)
tubular = lt_read_tubular_geometry(cfg.Frequency.TubularWorkbook, ...
    cfg.Frequency.TubularSheet, cfg.Material.Density);
if abs(tubular.BottomElevation_mm(1) - model.LoadElevation_mm) > 1e-7
    error('LatticeTowerOptimization:TubularInterfaceMismatch', ...
        ['Tubular bottom elevation %.6f mm does not match the transition-', ...
         'top master elevation %.6f mm.'], ...
        tubular.BottomElevation_mm(1), model.LoadElevation_mm);
end
nLatticeNode = size(model.Nodes, 1);
nLatticeDof = 6 * nLatticeNode;
nTube = tubular.SegmentCount;
nAugmentedNode = nLatticeNode + nTube + 1;
nAugmentedDof = 6 * nAugmentedNode;
K = sparse(nAugmentedDof, nAugmentedDof);
K(1:nLatticeDof, 1:nLatticeDof) = system.K;
massDiagonal = zeros(nAugmentedDof, 1);
for elementID = 1:height(model.Elements)
    group = model.Elements.GroupID(elementID);
    section = sections(sectionID(group), :);
    memberMass = cfg.Material.Density * section.Area_mm2 ...
        * model.Elements.Length_mm(elementID);
    for node = [model.Elements.NodeI(elementID), ...
            model.Elements.NodeJ(elementID)]
        translation = 6 * (node - 1) + (1:3);
        massDiagonal(translation) = massDiagonal(translation) ...
            + memberMass / 2;
    end
end
for segment = 1:nTube
    if segment == 1
        nodeI = model.MasterNode;
    else
        nodeI = nLatticeNode + segment - 1;
    end
    nodeJ = nLatticeNode + segment;
    xi = [0, 0, tubular.BottomElevation_mm(segment)];
    xj = [0, 0, tubular.TopElevation_mm(segment)];
    section = meanTubularSection(tubular, segment);
    element = lt_frame3d_element(xi, xj, section, cfg.Material, ...
        false(1, 12));
    dofs = [6 * (nodeI - 1) + (1:6), 6 * (nodeJ - 1) + (1:6)];
    K(dofs, dofs) = K(dofs, dofs) + element.KGlobal;
    segmentMass = tubular.SegmentMass_kg(segment);
    for node = [nodeI, nodeJ]
        translation = 6 * (node - 1) + (1:3);
        massDiagonal(translation) = massDiagonal(translation) ...
            + segmentMass / 2;
    end
end
K = 0.5 * (K + K.');
masterTranslation = 6 * (model.MasterNode - 1) + (1:3);
massDiagonal(masterTranslation) = massDiagonal(masterTranslation) ...
    + cfg.Frequency.TransitionPieceMass_kg;
hubNode = nAugmentedNode;
hubTranslation = 6 * (hubNode - 1) + (1:3);
equipmentMass = cfg.Frequency.NacelleMass_kg ...
    + cfg.Frequency.RotorMass_kg ...
    + cfg.Frequency.AdditionalTopMass_kg;
massDiagonal(hubTranslation) = massDiagonal(hubTranslation) ...
    + equipmentMass;
M = spdiags(massDiagonal, 0, nAugmentedDof, nAugmentedDof);
nLatticeReduced = size(system.Constraint.C, 2);
nReduced = nLatticeReduced + 6 * nTube;
C = sparse(nAugmentedDof, nReduced);
C(1:nLatticeDof, 1:nLatticeReduced) = system.Constraint.C;
tubeRows = nLatticeDof + (1:6 * nTube);
tubeColumns = nLatticeReduced + (1:6 * nTube);
C(tubeRows, tubeColumns) = speye(6 * nTube);
offset = [0; 0; tubular.HubElevation_mm ...
    - tubular.TopElevation_mm(end)];
B = [eye(3), -lt_skew(offset); zeros(3), eye(3)];
hubRows = 6 * (hubNode - 1) + (1:6);
topTubeColumns = nLatticeReduced + 6 * (nTube - 1) + (1:6);
C(hubRows, topTubeColumns) = B;
Kr = C.' * K * C;
Mr = C.' * M * C;
rowMaximum = full(max(abs(Kr), [], 2));
active = rowMaximum > 0;
if any(full(max(abs(Kr(~active, active)), [], 2)) > 0)
    error('LatticeTowerOptimization:ModalConstraintFailure', ...
        'An inactive modal DOF retains nonzero stiffness coupling.');
end
Ka = 1000 * Kr(active, active);
Ma = Mr(active, active);
massDof = full(diag(Ma)) > max(1, max(abs(diag(Ma)))) * 1e-12;
masslessDof = ~massDof;
Kdd = Ka(massDof, massDof);
Mdd = Ma(massDof, massDof);
if any(masslessDof)
    Kds = Ka(massDof, masslessDof);
    Kss = Ka(masslessDof, masslessDof);
    Kcondensed = Kdd - Kds * (Kss \ Kds.');
else
    Kcondensed = Kdd;
end
Kcondensed = 0.5 * (Kcondensed + Kcondensed.');
nMode = min(cfg.Frequency.NumberOfModes, size(Kcondensed, 1) - 1);
try
    eigenvalues = eigs(Kcondensed, Mdd, nMode, 'smallestabs', ...
        'Tolerance', 1e-9, 'MaxIterations', 2000);
catch
    eigenvalues = eig(full(Kcondensed), full(Mdd));
end
eigenvalues = real(eigenvalues(:));
eigenvalues = sort(eigenvalues(isfinite(eigenvalues) & eigenvalues > 0));
frequencies = sqrt(eigenvalues) / (2 * pi);
frequencies = frequencies(1:min(nMode, numel(frequencies)));
if isempty(frequencies)
    error('LatticeTowerOptimization:ModalAnalysisFailure', ...
        'No positive flexible eigenfrequency was recovered.');
end
oneP = cfg.Frequency.OneP_Hz;
rawSeparation = abs(frequencies - oneP) / oneP;
lowerFrequency = frequencies * (1 - cfg.Frequency.UncertaintyFraction);
upperFrequency = frequencies * (1 + cfg.Frequency.UncertaintyFraction);
robustDistance = max(0, max(lowerFrequency - oneP, oneP - upperFrequency));
robustSeparation = robustDistance / oneP;
modal.Frequencies_Hz = frequencies;
modal.FirstFrequency_Hz = frequencies(1);
modal.RawSeparationRatio = rawSeparation(1);
modal.RobustSeparationRatio = robustSeparation(1);
modal.ConstraintRatio = cfg.Frequency.RequiredSeparation ...
    / max(robustSeparation(1), realmin);
modal.TubularMass_kg = tubular.TotalMass_kg;
modal.TransitionPieceMass_kg = cfg.Frequency.TransitionPieceMass_kg;
modal.TopEquipmentMass_kg = equipmentMass;
modal.TotalExternalDynamicMass_kg = tubular.TotalMass_kg ...
    + cfg.Frequency.TransitionPieceMass_kg + equipmentMass;
modal.TopEquivalentMass_kg = cfg.Frequency.TransitionPieceMass_kg ...
    + equipmentMass;
modal.TubularSegmentCount = nTube;
modal.HubElevation_mm = tubular.HubElevation_mm;
end
function section = meanTubularSection(tubular, segment)
d0 = tubular.BottomDiameter_mm(segment);
d1 = tubular.TopDiameter_mm(segment);
t = tubular.Thickness_mm(segment);
meanDiameter = (d0 + d1) / 2;
section.Area_mm2 = pi * t * (meanDiameter - t);
gaussOffset = (d1 - d0) / (2 * sqrt(3));
diameters = meanDiameter + [-gaussOffset, gaussOffset];
inner = diameters - 2 * t;
section.I_mm4 = mean(pi / 64 * (diameters.^4 - inner.^4));
section.J_mm4 = 2 * section.I_mm4;
end
