function damage = constraint_markov_damage(transfer,thickness,memberClass,markov,cfg,upperHull,upperTransfer)
if nargin<6,upperHull=false;end
hasInterval=(nargin>=7&&~isempty(upperTransfer));
if hasInterval
 upperTransfer=upperTransfer(:);
 assert(numel(upperTransfer)==numel(transfer)&&all(upperTransfer>=transfer(:))&&~upperHull);
end
transfer=transfer(:);thickness=thickness(:);memberClass=memberClass(:);
assert(all(transfer>=0),'Transfer must be nonnegative nominal stress.');
[r,c]=find(markov.Cycles>0);idx=sub2ind(size(markov.Cycles),r,c);
mu=markov.Mean_kNm(r).'*1e6;
cycleRange_Nmm=markov.Amplitude_kNm(c).'*1e6;
cycles=markov.Cycles(idx).';damage=zeros(size(transfer));
for first=1:64:numel(transfer)
    rows=first:min(first+63,numel(transfer));t=transfer(rows);
    mean=t*mu;stress=t*cycleRange_Nmm;
    corrected=mean>0;
    if cfg.Fatigue.CompressiveMeanCorrection,corrected=mean~=0;end
    stress(corrected)=stress(corrected)*cfg.Fatigue.UltimateStrength_MPa ...
        ./ (cfg.Fatigue.UltimateStrength_MPa-mean(corrected));
    stress(mean>=cfg.Fatigue.UltimateStrength_MPa)=inf;
    stress=stress.*max(1,(thickness(rows)/cfg.Fatigue.ReferenceThickness_mm).^0.25) ...
        *(cfg.Fatigue.GammaM*cfg.Fatigue.GammaN*cfg.Fatigue.GammaF);
    a1=repmat(10^11.261,numel(rows),1);a2=repmat(10^14.101,numel(rows),1);
    knee=repmat(26.32,numel(rows),1);leg=memberClass(rows)==1;
    a1(leg)=10^11.855;a2(leg)=10^15.091;knee(leg)=41.52;
    hi=stress>=knee;term=stress.^5./a2;
    highValue=stress.^3./a1;
    if upperHull,highValue=max(highValue,knee.^5./a2);end
    term(hi)=highValue(hi);
    if hasInterval
        limit=knee.^3./a1;
        cand=~hi & term>limit;
        if any(cand,'all')
            [ii,jj]=find(cand);
            u=upperTransfer(rows(ii));mu2=mu(jj);amp2=cycleRange_Nmm(jj);
            mean2=u.*mu2(:); stress2=u.*amp2(:);
            take=mean2>0;
            if cfg.Fatigue.CompressiveMeanCorrection,take=mean2~=0;end
            stress2(take)=stress2(take)*cfg.Fatigue.UltimateStrength_MPa./(cfg.Fatigue.UltimateStrength_MPa-mean2(take));
            stress2(mean2>=cfg.Fatigue.UltimateStrength_MPa)=inf;
            stress2=stress2.*max(1,(thickness(rows(ii))/cfg.Fatigue.ReferenceThickness_mm).^0.25) ...
                *(cfg.Fatigue.GammaM*cfg.Fatigue.GammaN*cfg.Fatigue.GammaF);
            crosses=stress2>=knee(ii);
            ij=sub2ind(size(term),ii(crosses),jj(crosses));
            term(ij)=limit(ii(crosses));
        end
    end
    damage(rows)=sum(term.*cycles,2);
end
end
