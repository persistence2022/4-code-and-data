function out = fatigue_fatigue_constraints(h,model,cfg,step)
n=h.NumberOfElements;A=h.Area(1:n);W=h.W(1:n);
pc=h.Fatigue.MyCos;ps=h.Fatigue.MySin;pz=h.Fatigue.Mz;
angles=deg2rad(0:step:360);assert(abs(rad2deg(angles(end))-360)<1e-9);
lower=zeros(1,n);critical=lower;
for k=1:numel(angles)
    p=pc*cos(angles(k))+ps*sin(angles(k));s=nominal(p,A,W);
    take=s>lower;lower(take)=s(take);critical(take)=angles(k);
end
axial=max(hypot(pc([1 7],:),ps([1 7],:)),[],1)./A;
mom=max(sqrt(pc([5 11],:).^2+pc([6 12],:).^2 ...
    +ps([5 11],:).^2+ps([6 12],:).^2),[],1)./W;
amplitude=axial+mom;
upper=lower+amplitude*(2*sin(deg2rad(step)/4)^2)+1e-12*(1+lower);
ref=h.Fatigue.ReferenceMoment_Nmm;tlo=lower(:)/ref;thi=upper(:)/ref;
tz=nominal(pz,A,W).'/ref;
my=lt_read_markov(cfg.Fatigue.MarkovWorkbook,cfg.Fatigue.MySheet);
mz=lt_read_markov(cfg.Fatigue.MarkovWorkbook,cfg.Fatigue.MzSheet);
assert(cfg.Fatigue.UltimateStrength_MPa==345 && ~cfg.Fatigue.CompressiveMeanCorrection, ...
    'fatigue:MeanConvention','Fixed S1 repair uses parameter345 with no compression benefit.');
my.Mean_kNm=abs(my.Mean_kNm);mz.Mean_kNm=abs(mz.Mean_kNm);
rawLo=constraint_markov_damage(tlo,h.ElementThickness,h.MemberClass,my,cfg,false,thi);
rawMz=constraint_markov_damage(tz,h.ElementThickness,h.MemberClass,mz,cfg,false);
hi=constraint_markov_damage(thi,h.ElementThickness,h.MemberClass,my,cfg,true);
out.MemberLower=rawLo+rawMz;out.MemberUpper=hi+rawMz;
out.Lower=max(out.MemberLower)/cfg.Fatigue.AllowableDamage;
out.Upper=max(out.MemberUpper)/cfg.Fatigue.AllowableDamage;
out.MemberRatio=out.MemberUpper/cfg.Fatigue.AllowableDamage;
out.GroupRatio=accumarray(model.Elements.GroupID,out.MemberRatio, ...
    [height(model.Groups) 1],@max,0);
out.MemberLowerY=rawLo;out.MemberUpperY=hi;out.MemberZ=rawMz;
out.TransferLower=tlo;out.TransferUpper=thi;out.TransferMz=tz;
out.CriticalAngles_deg=rad2deg(critical(:));out.Step_deg=step;
out.ContinuousUpperBound=true;out.FormalDirectedRounding=false;
out.MeanConvention='S1_absolute';
out.StaticGravityMeanIncluded=false;out.JointPhasesAvailable=false;
out.FuParameter_MPa=345;
out.Scope='Absolute provided component means; provided independent My/Mz Markov nominal-stress model; lower and upper envelopes of the rounded S-N branches';
end
function s=nominal(p,A,W)
s=max(abs(p([1 7],:)),[],1)./A+max(hypot(p([5 11],:),p([6 12],:)),[],1)./W;
end
