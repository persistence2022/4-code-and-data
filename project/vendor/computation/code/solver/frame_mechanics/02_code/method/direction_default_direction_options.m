function options = direction_default_direction_options(options)
if nargin == 0 || isempty(options), options = struct(); end
defaults.AngularRangeDeg = [0, 360];
defaults.GridStepsDeg = [5, 1, 0.25];
defaults.InitialStepDeg = 5;
defaults.AbsoluteTolerance = 1e-5;
defaults.MaxIntervals = 20000;
defaults.NumericMargin = 1e-10;
defaults.ExportFatigueHarmonics = true;
defaults.UseConvexNormBounds = true;
defaults.Verbose = false;
names = fieldnames(defaults);
for i = 1:numel(names)
    if ~isfield(options, names{i}), options.(names{i}) = defaults.(names{i}); end
end
assert(numel(options.AngularRangeDeg) == 2 ...
    && all(isfinite(options.AngularRangeDeg)) ...
    && options.AngularRangeDeg(2) > options.AngularRangeDeg(1));
assert(all(isfinite(options.GridStepsDeg)) && all(options.GridStepsDeg > 0));
assert(isfinite(options.InitialStepDeg) && options.InitialStepDeg > 0);
assert(isfinite(options.AbsoluteTolerance) && options.AbsoluteTolerance > 0);
assert(options.MaxIntervals >= 2 && options.MaxIntervals == floor(options.MaxIntervals));
assert(isfinite(options.NumericMargin) && options.NumericMargin >= 0);
end
