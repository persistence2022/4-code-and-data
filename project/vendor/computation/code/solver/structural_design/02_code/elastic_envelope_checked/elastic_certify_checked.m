function cert=elastic_certify_checked(h,model,sections,ids,options)
if nargin<5,options=struct;end
checkScalar(h.NumberOfElements,1,inf,true);checkScalar(h.NumberOfLoadCases,1,inf,true);
n=h.NumberOfElements;nc=h.NumberOfLoadCases;
checkScalar(h.UtilizationTarget,realmin,1,false);
assert(istable(model.Elements)&&height(model.Elements)==n,'elastic:InvalidInput','Element table size mismatch.');
assert(istable(sections)&&isnumeric(ids)&&isvector(ids)&&all(isfinite(ids))&&all(ids>=1&ids==fix(ids)&ids<=height(sections)), ...
 'elastic:InvalidInput','Invalid section indices.');
g=model.Elements.GroupID(:);assert(isnumeric(g)&&all(isfinite(g))&&all(g>=1&g==fix(g)&g<=numel(ids)), ...
 'elastic:InvalidInput','Invalid group mapping.');
for f={'P0','Pc','Ps'}
 a=h.(f{1});assert(isnumeric(a)&&isreal(a)&&isequal(size(a),[12,n*nc])&&all(isfinite(a),'all'), ...
  'elastic:InvalidInput','Action harmonics must be finite real 12-by-(nElement*nCase) arrays.');
end
q=h.SpatialQuadratic;assert(isnumeric(q)&&isreal(q)&&isequal(size(q),[3,n*nc])&&all(isfinite(q),'all')&&all(q(1,:)==0), ...
 'elastic:InvalidInput','Prepared spatial term must be finite, with zero axial quadratic.');
sid=ids(g);s=sections(sid,:);
for f={'D_mm','T_mm','Area_mm2','I_mm4','J_mm4','W_mm3','FDesign_MPa'}
 a=s.(f{1});assert(isnumeric(a)&&isreal(a)&&all(isfinite(a)&a>0),'elastic:InvalidInput','Section properties and resistance must be positive finite real values.');
end
assert(all(2*s.T_mm<s.D_mm),'elastic:InvalidInput','Require an intact annulus with0<t<D/2.');
d=s.D_mm-2*s.T_mm;A=pi*(s.D_mm.^2-d.^2)/4;I=pi*(s.D_mm.^4-d.^4)/64;
expected=[A I 2*I 2*I./s.D_mm];given=[s.Area_mm2 s.I_mm4 s.J_mm4 s.W_mm3];
assert(max(abs(given./expected-1),[],'all')<=1e-8,'elastic:InvalidInput','Section properties disagree with declared annular D/t.');
if isfield(h,'SectionID'),assert(isequal(h.SectionID(:),ids(:)),'elastic:InvalidInput','Harmonics and supplied design section IDs differ.');end
if isfield(h,'GroupID'),assert(isequal(h.GroupID(:),g),'elastic:InvalidInput','Harmonics and element group IDs differ.');end
for pair={'Area','Area_mm2';'W','W_mm3';'FDesign','FDesign_MPa'}.'
 f=pair{1};sf=pair{2};
 if isfield(h,f)
  a=h.(f);reference=repmat(s.(sf).',1,nc);
  assert(isequal(size(a),size(reference))&&all(isfinite(a))&&max(abs(a./reference-1))<=1e-8,'elastic:InvalidInput','Harmonic property metadata and supplied design differ.');
 end
end
assert(isstruct(options)&&isscalar(options),'elastic:InvalidInput','Options must be a scalar struct.');
if isfield(options,'AngularRangeDeg')
 a=options.AngularRangeDeg;assert(isnumeric(a)&&isreal(a)&&numel(a)==2&&all(isfinite(a))&&a(2)>a(1)&&a(2)-a(1)<=360,'elastic:InvalidInput','Invalid angular domain.');options.AngularRangeDeg=a(:).';
end
if isfield(options,'InitialSpatialEdges')
 a=options.InitialSpatialEdges;assert(isnumeric(a)&&isreal(a)&&isvector(a)&&numel(a)>=2&&all(isfinite(a))&&a(1)==0&&a(end)==1&&all(diff(a)>0),'elastic:InvalidInput','Invalid spatial partition.');options.InitialSpatialEdges=a(:).';
end
for f={'InitialStepDeg','AbsoluteTolerance','AcceptanceThreshold'}
 if isfield(options,f{1}),checkScalar(options.(f{1}),realmin,inf,false);end
end
if isfield(options,'NumericMargin'),checkScalar(options.NumericMargin,0,inf,false);end
if isfield(options,'MaxIntervals'),checkScalar(options.MaxIntervals,2,inf,true);end
if isfield(options,'DecisionThreshold')
 a=options.DecisionThreshold;assert(isnumeric(a)&&isreal(a)&&isscalar(a)&&(isnan(a)||(isfinite(a)&&a>0)),'elastic:InvalidInput','Decision threshold must be finite positive, or NaN for full tolerance.');
end
if isfield(options,'ReturnLeaves'),a=options.ReturnLeaves;assert(isscalar(a)&&(islogical(a)||(isnumeric(a)&&isreal(a)&&isfinite(a)&&any(a==[0 1]))),'elastic:InvalidInput','ReturnLeaves must be a scalar boolean.');end
cert=elastic_certify(h,model,sections,ids,options);
cert.InputValidation="checked: finite real harmonics, positive intact annulus/resistance, consistent design metadata, finite valid domain and decision parameters";
end
function checkScalar(a,minimum,maximum,integer)
assert(isnumeric(a)&&isreal(a)&&isscalar(a)&&isfinite(a)&&a>=minimum&&a<=maximum&&(~integer||a==fix(a)), ...
 'elastic:InvalidInput','Invalid scalar parameter.');
end
