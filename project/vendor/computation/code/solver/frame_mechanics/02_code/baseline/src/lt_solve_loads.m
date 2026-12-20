function fullDisplacements = lt_solve_loads(system, fullLoads, cfg)
reducedLoads = system.Constraint.C.' * fullLoads;
inactive = ~system.ActiveReducedDofs;
if any(abs(reducedLoads(inactive, :)) > ...
        1e-8 * max(1, norm(reducedLoads, inf)), 'all')
    error('LatticeTowerOptimization:LoadedMechanism', ...
        'An applied load acts on a zero-stiffness degree of freedom.');
end
activeLoads = reducedLoads(system.ActiveReducedDofs, :);
scaled = lt_solve_scaled(system, system.ScalingMatrix * activeLoads);
activeDisplacements = system.ScalingMatrix * scaled;
for refinement = 1:cfg.Analysis.MaximumIterativeRefinements
    residual = activeLoads - system.KActive * activeDisplacements;
    relative = vecnorm(residual, inf, 1) ./ ...
        max(1, vecnorm(activeLoads, inf, 1));
    if max(relative) <= cfg.Analysis.LinearSolveTolerance
        break;
    end
    correction = lt_solve_scaled(system, ...
        system.ScalingMatrix * residual);
    activeDisplacements = activeDisplacements + ...
        system.ScalingMatrix * correction;
end
reducedDisplacements = zeros(size(system.Constraint.C, 2), ...
    size(fullLoads, 2));
reducedDisplacements(system.ActiveReducedDofs, :) = activeDisplacements;
fullDisplacements = system.Constraint.C * reducedDisplacements;
end
