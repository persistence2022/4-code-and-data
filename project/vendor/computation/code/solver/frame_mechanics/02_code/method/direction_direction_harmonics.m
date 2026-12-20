function h = direction_direction_harmonics(model, sections, sectionID, cfg, options)
if nargin < 5, options = struct(); end
options = direction_default_direction_options(options);
started = tic;
system = lt_assemble_system(model, sections, sectionID, cfg);
nElement = height(model.Elements);
nCase = size(cfg.Load.Matrix, 1);
nDof = 6 * size(model.Nodes, 1);
master = 6 * (model.MasterNode - 1) + (1:6);
loads = zeros(nDof, 3*nCase);
gamma = zeros(1, 3*nCase);
for j = 1:nCase
    v = cfg.Load.Matrix(j, :);
    k = 3*(j-1) + (1:3);
    loads(:, k(1)) = v(5) * system.FGravity;
    loads(master, k(1)) = loads(master, k(1)) + [0;0;v(4);0;0;v(2)];
    loads(master, k(2)) = [v(3);0;0;0;v(1);0];
    loads(master, k(3)) = [0;v(3);0;-v(1);0;0];
    gamma(k(1)) = v(5);
end
u = lt_solve_loads(system, loads, cfg);
p0 = zeros(12, nElement, nCase);
pc = p0; ps = p0;
for e = 1:nElement
    cache = system.ElementCache{e};
    force = lt_recover_element_force_batch(cache, u(cache.Dofs, :), gamma);
    p0(:,e,:) = reshape(force(:,1:3:end),12,1,nCase);
    pc(:,e,:) = reshape(force(:,2:3:end),12,1,nCase);
    ps(:,e,:) = reshape(force(:,3:3:end),12,1,nCase);
end
h.P0 = reshape(p0, 12, []);
h.Pc = reshape(pc, 12, []);
h.Ps = reshape(ps, 12, []);
h.U0 = u(:,1:3:end); h.Uc = u(:,2:3:end); h.Us = u(:,3:3:end);
h.Top0 = h.U0(master(1:2),:);
h.Topc = h.Uc(master(1:2),:);
h.Tops = h.Us(master(1:2),:);
h.NumberOfElements = nElement;
h.NumberOfLoadCases = nCase;
h.ElementIndex = repmat(1:nElement,1,nCase);
h.LoadCaseIndex = repelem(1:nCase,nElement);
h.SectionID = sectionID(:);
properties = zeros(nElement, 9);
for e = 1:nElement
    cache = system.ElementCache{e};
    sec = sections(cache.SectionID,:);
    check = lt_check_element_batch(zeros(12,1),sec,cache.Length, ...
        model.Elements.MemberClass(e),cfg);
    properties(e,:) = [sec.Area_mm2,sec.W_mm3,sec.FDesign_MPa, ...
        check.Phi,check.NEuler_N,check.Slenderness,check.DoverTRatio, ...
        sec.T_mm,model.Elements.MemberClass(e)];
end
allProps = repmat(properties,nCase,1).';
h.Area = allProps(1,:); h.W = allProps(2,:);
h.FDesign = allProps(3,:); h.Phi = allProps(4,:); h.NEuler = allProps(5,:);
h.MaximumSlendernessRatio = max(properties(:,6))/cfg.Design.UtilizationTarget;
h.MaximumDoverTRatio = max(properties(:,7));
h.ElementThickness = properties(:,8);
h.MemberClass = properties(:,9);
h.UtilizationTarget = cfg.Design.UtilizationTarget;
h.TopDisplacementLimit = cfg.Design.TopDisplacementLimit;
h.StabilityEquation = cfg.Design.StabilityEquation;
h.EulerDenominatorFloor = cfg.Design.EulerDenominatorFloor;
h.AmplitudeBounds = direction_direction_amplitude_bounds(h);
h.Config = cfg;
h.BasisLoadMatrix = loads;
h.BasisDisplacements = u;
h.BasisGravityFactors = gamma;
h.System = system;
reducedLoads = system.Constraint.C.'*loads;
activeLoads = reducedLoads(system.ActiveReducedDofs,:);
residual = system.Constraint.C.'*(system.K*u-loads);
activeResidual = residual(system.ActiveReducedDofs,:);
h.Diagnostics.MaximumBasisReducedResidual = max(vecnorm(activeResidual,inf,1) ...
    ./ max(1,vecnorm(activeLoads,inf,1)));
if ~isfinite(h.Diagnostics.MaximumBasisReducedResidual) ...
        || h.Diagnostics.MaximumBasisReducedResidual>cfg.Analysis.EquilibriumTolerance
    error('direction:BasisSolveResidual', ...
        'Harmonic basis residual %.3e exceeds the configured tolerance %.3e.', ...
        h.Diagnostics.MaximumBasisReducedResidual,cfg.Analysis.EquilibriumTolerance);
end
h.Diagnostics.ConditionEstimate = system.ConditionEstimate;
h.Diagnostics.UltimateRightHandSides = 3*nCase;
h.Diagnostics.HarmonicModel = 'p(theta)=p0+pc*cos(theta)+ps*sin(theta)';
if options.ExportFatigueHarmonics
    reference = cfg.Fatigue.ReferenceMoment_Nmm;
    f = zeros(nDof,3);
    f(master(5),1) = reference;
    f(master(4),2) = -reference;
    f(master(6),3) = reference;
    uf = lt_solve_loads(system,f,cfg);
    h.Fatigue.MyCos = zeros(12,nElement);
    h.Fatigue.MySin = zeros(12,nElement);
    h.Fatigue.Mz = zeros(12,nElement);
    for e = 1:nElement
        cache = system.ElementCache{e};
        pf = lt_recover_element_force_batch(cache,uf(cache.Dofs,:),0);
        h.Fatigue.MyCos(:,e) = pf(:,1);
        h.Fatigue.MySin(:,e) = pf(:,2);
        h.Fatigue.Mz(:,e) = pf(:,3);
    end
    h.Fatigue.ReferenceMoment_Nmm = reference;
    h.Fatigue.Certified = false;
    h.Fatigue.Scope = 'Force harmonics only; no continuous fatigue certificate';
end
h.Diagnostics.PreparationSeconds = toc(started);
end
