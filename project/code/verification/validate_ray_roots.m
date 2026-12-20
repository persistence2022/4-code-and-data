function summary=validate_ray_roots(root)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
out=fullfile(root,'validation','continuous','mechanisms');F=jsondecode(fileread(fullfile(out,'ray_decimal_fixtures.json')));rows={};
for i=1:numel(F)
 f=F(i);[x,info]=continuous_theory_ray_exit(f.a,f.v,f.w);
 relative=0;
 if strcmp(f.ExpectedClass,'infinite'),expected=Inf;err=0;pass=isinf(x)&&x>0;else,expected=f.Expected;err=abs(x-f.Expected)/max(1,abs(f.Expected));pass=isfinite(x)&&err<1e-12;if f.Expected~=0,relative=abs(x-f.Expected)/abs(f.Expected);end;end
 if strcmp(f.Label,'extreme_relative_ray'),pass=pass&&relative<1e-12;end
 a=f.a;v=f.v;w=f.w;V=v.'*v;b=a.'*v;c=w*w-a.'*a;
 naive=(-b+sqrt(b*b+V*c))/V;
 naiveFailed=strcmp(f.ExpectedClass,'finite')&&(~isfinite(naive)||abs(naive-f.Expected)>1e-10*max(1,abs(f.Expected)));
 rows{end+1}=struct('Index',i,'Label',string(f.Label),'Exponent',f.Exponent,'ExpectedClass',string(f.ExpectedClass),'Expected',expected,'Actual',x,'ScaledAbsError',err,'RelativeError',relative,'Pass',pass,'NaiveFailed',naiveFailed,'BaselineRoundoffClipped',info.BaselineRoundoffClipped);
end
T=struct2table(vertcat(rows{:}));writetable(T,fullfile(out,'ray_matlab_validation.csv'));assert(all(T.Pass),'continuous:rayValidation','Stable ray formula differs from independent decimal reference.');
summary=struct('Cases',height(T),'Passed',sum(T.Pass),'MaximumScaledAbsError',max(T.ScaledAbsError),'MaximumNonzeroRelativeError',max(T.RelativeError),'UnscaledQuadraticFailures',sum(T.NaiveFailed),'MomentScaleExponents',unique(T.Exponent).','Evidence','MATLAB binary64 stable scaled formula versus independently generated Python Decimal 220-digit roots; edge cases include zero ray, zero affine vector, tangent/outward/inward boundary, common scales 1e-180 to1e180 and ray values 1e-250/1e250. Acceptance uses absolute error scaled by max(1,abs(reference)); the four extreme-relative-ray cases also require relative error below1e-12.');
fid=fopen(fullfile(out,'ray_validation_summary.json'),'w','n','UTF-8');cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(summary),'char');disp(summary);
end
