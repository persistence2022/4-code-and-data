function phi = lt_stability_phi(lambda, fy, E, columnCurve)
lambdaBar = lambda / pi * sqrt(fy / E);
switch lower(columnCurve)
    case 'a'
        alpha1 = 0.41;
        alpha2 = 0.986;
        alpha3 = 0.152;
    case 'b'
        alpha1 = 0.65;
        alpha2 = 0.965;
        alpha3 = 0.300;
    otherwise
        error('LatticeTowerOptimization:InvalidColumnCurve', ...
            'ColumnCurve must be a or b.');
end
if lambdaBar <= 0.215
    phi = 1 - alpha1 * lambdaBar^2;
else
    expression = alpha2 + alpha3 * lambdaBar + lambdaBar^2;
    discriminant = max(expression^2 - 4 * lambdaBar^2, 0);
    phi = (expression - sqrt(discriminant)) / (2 * lambdaBar^2);
end
phi = min(max(phi, eps), 1);
end
