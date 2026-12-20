function [phi,meta]=column_phi_select(lambda,Fy_MPa,E_MPa,ColumnCurve,GradeYield_MPa,PhiPolicy)
arguments
 lambda double {mustBeFinite,mustBeNonnegative}
 Fy_MPa double {mustBeFinite,mustBePositive}
 E_MPa double {mustBeFinite,mustBePositive}
 ColumnCurve (1,1) string
 GradeYield_MPa double {mustBeFinite,mustBePositive}
 PhiPolicy (1,1) string
end
meta=struct('Policy',PhiPolicy,'Curve',ColumnCurve,'GradeYield_MPa',GradeYield_MPa,'Fy_MPa',Fy_MPa);
phi=column_phi_gb50017(lambda,Fy_MPa,E_MPa,ColumnCurve);
meta.AnalyticD05=phi;meta.LambdaOverEpsilon=lambda.*sqrt(GradeYield_MPa/235);
meta.TableRangeExceeded=false(size(phi));
if PhiPolicy=="analytic-D05"
 meta.Interpolation="none";return
end
assert(PhiPolicy=="table-grade-D01D02",'column:PhiPolicy','Use explicit table-grade-D01D02 or analytic-D05.');
assert(all(E_MPa==206000,'all'),'column:TableE','Printed table policy fixes standard steel E=206000 MPa; use analytic-D05 for another E.');
assert(any(ColumnCurve==["a","b"]),'column:TableCurve','Digitized tables support a or b only.');
persistent T
if isempty(T),T=readtable(fullfile(fileparts(mfilename('fullpath')),'gb50017_table_D_ab.csv'),'Delimiter',',','Encoding','UTF-8','TextType','string');end
tt=T(T.Curve==ColumnCurve,:);x=meta.LambdaOverEpsilon;
in=x<=max(tt.LambdaOverEpsilon);
phi(in)=interp1(tt.LambdaOverEpsilon,tt.Phi,x(in),'linear');
meta.TableRangeExceeded=~in;
meta.Interpolation="piecewise linear in lambda/epsilon_k; D05 thickness fy beyond printed range";
end
