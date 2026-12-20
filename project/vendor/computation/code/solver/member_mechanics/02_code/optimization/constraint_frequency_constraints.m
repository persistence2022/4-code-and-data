function out = constraint_frequency_constraints(frequencies,p,range)
if nargin<3,range=p.RotorSpeedRatioRange;end
f=frequencies(:);assert(numel(f)>=max(p.FrequencyModes),'Missing requested modes');
f=f(p.FrequencyModes);fl=f*(1-p.FrequencyUncertaintyFraction);
fu=f*(1+p.FrequencyUncertaintyFraction);
bands=p.RatedRotorFrequency_Hz*p.FrequencyHarmonics(:)*range(:).';
ratio=zeros(numel(f),size(bands,1));separation=ratio;
for k=1:size(bands,1)
    a=bands(k,1);b=bands(k,2);assert(a>0&&b>=a);
    gap=max(0,max(fl/b-1,1-fu/a));
    separation(:,k)=gap;ratio(:,k)=p.RequiredFrequencySeparation./max(gap,realmin);
end
out.Ratio=max(ratio,[],'all');out.PerModePerHarmonic=ratio;
out.Separation=separation;out.Bands_Hz=bands;out.Frequencies_Hz=f;
out.RotorSpeedRatioRange=range;
out.IsAssumedOperatingEnvelope=any(range~=[1 1]);
end
