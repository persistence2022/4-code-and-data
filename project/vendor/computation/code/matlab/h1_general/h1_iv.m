function z = h1_iv(op,a,b)
if nargin<3, b=[]; end
switch op
    case 'point'
        assert(isa(a,'double') && isscalar(a) && isfinite(a),'h1:point','Finite scalar double required.');
        z=[a,a];
    case 'add'
        z=[down(a(1)+b(1)),up(a(2)+b(2))];
    case 'sub'
        z=[down(a(1)-b(2)),up(a(2)-b(1))];
    case 'mul'
        q=[a(1)*b(1),a(1)*b(2),a(2)*b(1),a(2)*b(2)];
        z=[down(min(q)),up(max(q))];
    case 'div'
        assert(b(1)>0 || b(2)<0,'h1:division','Denominator interval includes zero.');
        inv=[down(1/b(2)),up(1/b(1))];
        z=h1_iv('mul',a,inv);
    case 'square'
        q=[a(1)*a(1),a(2)*a(2)];
        if a(1)<=0 && a(2)>=0, lo=0; else, lo=max(0,down(min(q))); end
        z=[lo,up(max(q))];
    case 'sqrt'
        assert(a(1)>=0,'h1:sqrt','Negative lower square-root argument.');
        z=[max(0,down(sqrt(a(1)))),up(sqrt(a(2)))];
    case 'up'
        z=up(a);
    case 'down'
        z=down(a);
    otherwise
        error('h1:intervalOp','Unknown interval operation %s.',op);
end
assert(all(~isnan(z)),'h1:intervalNaN','NaN in interval arithmetic.');
if numel(z)==2, assert(z(1)<=z(2),'h1:intervalOrder','Reversed interval.'); end
end
function y=up(x)
assert(isscalar(x) && ~isnan(x),'h1:roundInput','Scalar non-NaN input required.');
if x==inf, y=inf; return; end
if x==-inf, y=-realmax; return; end
if x==0, y=typecast(uint64(1),'double'); return; end
u=typecast(x,'uint64');
if x>0, u=u+uint64(1); else, u=u-uint64(1); end
y=typecast(u,'double');
end
function y=down(x)
y=-up(-x);
end
