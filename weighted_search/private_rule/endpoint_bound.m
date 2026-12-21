function [upper,groupUpper]=endpoint_bound(h,ta,tb,margin)
% Enclose the gradient factor in the same angular cell as the actions.
loss=2*sin((tb-ta)/4)^2;
pu=zeros(1,numel(h.Phi)); bu=pu; pl=pu;
for name={'I','J'}
    a=h.(['Action' name{1} '0']);c=h.(['Action' name{1} 'c']);s=h.(['Action' name{1} 's']);
    [lo,hi]=direction_harmonic_interval(a,c,s,ta,tb);ab=max(abs(lo),abs(hi));
    ea=a+c*cos(ta)+s*sin(ta);eb=a+c*cos(tb)+s*sin(tb);
    p=max(0,-lo(1,:));p=min(p,max([zeros(1,numel(p));-ea(1,:);-eb(1,:)],[],1)+hypot(c(1,:),s(1,:))*loss);
    b=hypot(ab(2,:),ab(3,:));amp=hypot(hypot(c(2,:),c(3,:)),hypot(s(2,:),s(3,:)));
    b=min(b,max(hypot(ea(2,:),ea(3,:)),hypot(eb(2,:),eb(3,:)))+amp*loss);
    pu=max(pu,p);bu=max(bu,b);
    pl=max(pl,-hi(1,:));
    if name{1}=='I'
        x=lo(2:3,:); y=hi(2:3,:);
    else
        u=lo(2:3,:); v=hi(2:3,:);
    end
end
% Ratio supremum over a rectangle. Intersecting x=y allows +1, while
% x=-y gives the minimum, so the remaining maxima occur at corners.
r=max(max(signed_ratio(x,u),signed_ratio(x,v)),max(signed_ratio(y,u),signed_ratio(y,v)));
r((y>=u)&(v>=x))=1;
beta=prod(1-.35*sqrt(min(1,pl./h.NEuler)).*(1-r),1);
v=pu./(h.Phi.*h.AxialScale)+beta.*bu./(h.BendingScale.*(1-.88*pu./h.NEuler));v(pu>=h.NEuler)=inf;
assert(~any(isnan(v))&&all(v>=0),'endpoint:InvalidBound','Interaction upper bounds must be nonnegative and contain no NaN.');
finite=isfinite(v);v(finite)=v(finite)+margin*(1+abs(v(finite)));upper=max(v);
member=max(reshape(v,h.NumberOfElements,[]),[],2);
groupUpper=accumarray(h.GroupID,member,[h.NumberOfGroups,1],@max,0);
end
