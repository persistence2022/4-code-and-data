function d=h1_transfer_domain(raw,ne)
assert(isequal(size(raw),[2 3]) && all(isfinite(raw),'all') && isfinite(ne) && ne>0);
lo=zeros(2,2);hi=lo;
for e=1:2
 if raw(e,2)==0 && raw(e,3)==0
  lo(e,:)=[raw(e,1) raw(e,1)];hi(e,:)=lo(e,:);
 else
  radius=h1_iv('sqrt',h1_iv('add',h1_iv('square',[raw(e,2) raw(e,2)]),h1_iv('square',[raw(e,3) raw(e,3)])));
  lo(e,:)=h1_iv('sub',[raw(e,1) raw(e,1)],radius);hi(e,:)=h1_iv('add',[raw(e,1) raw(e,1)],radius);
 end
end
globalmax=[max(0,max(hi(:,1))),max(0,max(hi(:,2)))];label='noteligible_domain_precision_unresolved';
if globalmax(2)<ne,label='eligible';elseif globalmax(1)>=ne,label='noteligible_Pmax_at_or_above_NE';end
d=struct('Status',label,'RawEndpointMinimumIntervals',lo,'RawEndpointMaximumIntervals',hi,'PositivePartGlobalMaximumInterval',globalmax,'NE',ne, ...
 'CompressionClippingUsed',true,'Rule','P=max(0,-N); global positive-part upper must be strictly below NE. Raw signed field remains the equilibrium variable.');
end
