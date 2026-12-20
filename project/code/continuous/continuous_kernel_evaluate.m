function out=continuous_kernel_evaluate(z,tau,budget,method)
fast=endsWith(method,'_fast');method=erase(method,'_fast');
opts=struct('Method',method,'Target','both','MaxBoxes',budget,'MaxDepth',32,'MaxSeconds',Inf,'Witnesses',true);
started=tic;
if ~strcmp(method,'hybrid')
 if fast,out=continuous_decide(z,tau,opts);else,out=baseline_decide(z,tau,opts);end
else
 out=norm_initial(z,tau);out.Method='hybrid';out.PrefilterJ=out.J.Decision;out.PrefilterR=out.R.Decision;
 for target={'J','R'}
  kind=target{1};pre=out.(kind);
  if pre.Decision==0&&pre.DomainEligible
   opts.Method='poly';opts.Target=kind;opts.MaxBoxes=max(0,budget-pre.BoxesEvaluated);
   if fast,post=continuous_decide(z,tau,opts);else,post=baseline_decide(z,tau,opts);end
   q=post.(kind);
   if pre.Lower>q.Lower,q.Lower=pre.Lower;q.Witness=pre.Witness;end
   for metric={'BoxesEvaluated','CertifiedBoxes','ClippingCrossedBoxes','PointEvaluations','InteractionProbes','Refinements','SetupSeconds','Seconds'}
    n=metric{1};q.(n)=q.(n)+pre.(n);
   end
   q.MaximumDepth=max(q.MaximumDepth,pre.MaximumDepth);out.(kind)=q;
  end
 end
end
out.Seconds=toc(started);
end
function out=norm_initial(z,tau)
z=baseline_canonical_field(z);out=baseline_decide(z,tau,struct('Method','norm','MaxBoxes',0));
if ~strcmp(out.Domain.Status,'eligible'),return;end
for target={'J','R'}
 kind=target{1};o=out.(kind);started=tic;upper=-inf;allPass=true;
 for sigma=[1,-1]
  for interval=[-1,0;0,1].'
   cellout=h1_cell(z,[0,1,interval.',sigma],kind);o.BoxesEvaluated=o.BoxesEvaluated+1;
   o.PointEvaluations=o.PointEvaluations+cellout.PointEvaluations;
   if strcmp(kind,'R'),o.InteractionProbes=o.InteractionProbes+cellout.PointEvaluations/2;else,o.InteractionProbes=o.InteractionProbes+cellout.PointEvaluations;end
   if cellout.Lower>o.Lower,o.Lower=cellout.Lower;o.Witness=cellout.Witness;end
   upper=max(upper,cellout.Upper);allPass=allPass&&cellout.Upper<=tau;o.CertifiedBoxes=o.CertifiedBoxes+(cellout.Upper<=tau);
  end
 end
 if o.Lower>tau,o.Decision=-1;o.StopReason='initial_norm_witness';elseif allPass,o.Decision=1;o.StopReason='initial_norm_pass';else,o.Decision=0;o.StopReason='initial_norm_undecided';end
 o.Upper=upper;o.UnresolvedBoxes=4-o.CertifiedBoxes;o.Seconds=toc(started);out.(kind)=o;
end
end
