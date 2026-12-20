function result=certify_field(field,tau,options)
if nargin<3,options=struct;end
validateattributes(tau,{'double'},{'real','finite','scalar'},mfilename,'tau');
assert(isstruct(options)&&isscalar(options),'continuous:options','Options must be a scalar structure.');
allowed={'Method','Target','MaxBoxes','MaxDepth','MaxSeconds','Witnesses'};
assert(all(ismember(fieldnames(options),allowed)),'continuous:unknownOption','Unknown option name; check spelling.');
for key={'MaxBoxes','MaxDepth'}
 n=key{1};if isfield(options,n),validateattributes(options.(n),{'double'},{'real','finite','scalar','integer','nonnegative'},mfilename,n);end
end
if isfield(options,'MaxSeconds'),validateattributes(options.MaxSeconds,{'double'},{'real','scalar','nonnegative','nonnan'},mfilename,'MaxSeconds');end
if isfield(options,'Witnesses'),validateattributes(options.Witnesses,{'logical'},{'scalar'},mfilename,'Witnesses');end
if isfield(options,'Method')
 assert((ischar(options.Method)&&isrow(options.Method))||(isstring(options.Method)&&isscalar(options.Method)),'continuous:method','Method must be scalar text.');
 assert(any(strcmp(options.Method,{'poly','norm'})),'continuous:method','Method must be poly or norm.');
end
if isfield(options,'Target')
 assert((ischar(options.Target)&&isrow(options.Target))||(isstring(options.Target)&&isscalar(options.Target)),'continuous:target','Target must be scalar text.');
 assert(any(strcmp(options.Target,{'J','R','both'})),'continuous:target','Target must be J, R, or both.');
end
z=baseline_canonical_field(field);
for key={'P','M0','M1','C'}
 n=key{1};validateattributes(z.(n),{'double'},{'real','finite','size',[2,3]},mfilename,n);
end
for key={'Ar','Br','NE','AlphaDenominator'}
 n=key{1};validateattributes(z.(n),{'double'},{'real','finite','scalar','positive'},mfilename,n);
end
validateattributes(z.AlphaNumerator,{'double'},{'real','finite','scalar','nonnegative'},mfilename,'AlphaNumerator');
result=continuous_decide(z,tau,options);
end
