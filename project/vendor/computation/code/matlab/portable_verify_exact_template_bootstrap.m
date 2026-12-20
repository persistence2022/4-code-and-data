function portable_verify_exact_template_bootstrap(dataDirectory, outputDirectory)
source = char(dataDirectory);
out = char(outputDirectory);
co = readtable(fullfile(fileparts(source),'cohort.csv'),'TextType','string');
cc = readtable(fullfile(source,'S4','common_constraints.csv'),'TextType','string');
test = co(co.Partition == "test",:);
slots = sort(unique(test.Slot));
assert(height(test)==48 && numel(slots)==8);
arms = ["a11","a10";"a11","a01";"a10","a00";"a01","a00"];
pass = false(48,4);
allArms = ["a00","a01","a10","a11"];
for i=1:48
    for j=1:4
        ix=cc.CaseName==test.CaseName(i) & cc.Arm==allArms(j);
        assert(nnz(ix)==9);
        pass(i,j)=all(cc.Upper(ix)<=1+1e-8);
    end
end
bars=nchoosek(1:15,7);
comp=diff([zeros(size(bars,1),1),bars,16*ones(size(bars,1),1)],1,2)-1;
weights=factorial(8)./prod(factorial(comp),2);
assert(size(comp,1)==6435 && all(sum(comp,2)==8));
assert(all(weights==round(weights)) && sum(weights)==8^8);
records=cell(4,1); allRows=table();
for c=1:4
    name=arms(c,1)+"-"+arms(c,2);
    delta=double(pass(:,allArms==arms(c,1)))-double(pass(:,allArms==arms(c,2)));
    gains=zeros(8,1);
    for k=1:8
        ix=test.Slot==slots(k); assert(nnz(ix)==6); gains(k)=sum(delta(ix));
    end
    sums=comp*gains;
    lo=8*min(gains);hi=8*max(gains);
    net=(lo:hi)'; counts=accumarray(sums-lo+1,weights,[hi-lo+1,1]);
    coeff=accumarray(gains-min(gains)+1,1,[max(gains)-min(gains)+1,1]);
    convCount=1;
    for k=1:8, convCount=conv(convCount,coeff); end
    assert(isequal(convCount(:),counts));
    assert(sum(counts)==8^8 && all(counts==round(counts)));
    cum=cumsum(counts);
    lower=net(find(40*cum>=8^8,1));
    upper=net(find(40*cum>=39*8^8,1));
    omit=nchoosek(1:8,2); deletion=zeros(28,1);
    for k=1:28, deletion(k)=100*(sum(gains)-sum(gains(omit(k,:))))/36; end
    row=table(repmat(name,numel(net),1),net,counts, ...
        'VariableNames',{'Contrast','NetGainSum','OrderedResampleCount'});
    allRows=[allRows;row];
    records{c}=struct('Contrast',name,'TemplateNetGains',gains', ...
        'ObservedDifference_pp',100*sum(gains)/48, ...
        'ExactLower_pp',100*lower/48,'ExactUpper_pp',100*upper/48, ...
        'DeleteTwoMinimum_pp',min(deletion),'DeleteTwoMaximum_pp',max(deletion));
end
py=readtable(fullfile(out,'exact_bootstrap_distribution.csv'),'TextType','string');
for i=1:height(py)
    ix=allRows.Contrast==py.Contrast(i) & allRows.NetGainSum==py.NetGainSum(i);
    assert(nnz(ix)==1 && allRows.OrderedResampleCount(ix)==py.OrderedResampleCount(i));
end
assert(sum(allRows.OrderedResampleCount)==4*8^8);
writetable(allRows,fullfile(out,'matlab_exact_distribution.csv'));
report=struct('Status','PASS_MATLAB_INDEPENDENT_EXACT_ENUMERATION', ...
    'MATLABVersion',version,'Release',version('-release'), ...
    'MATLABLicenseAvailable',license('test','MATLAB'), ...
    'WeakCompositionsPerContrast',6435,'WeightedOrderedResamplesPerContrast',8^8, ...
    'ContrastRecords',{records},'PythonPMFAllNonzeroCountsMatch',true, ...
    'ConvolutionAllCompositionCountsMatch',true,'StructuralSolves',0);
fid=fopen(fullfile(out,'matlab_verification.json'),'w','n','UTF-8');
assert(fid>=0); cleaner=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));
disp(jsonencode(report));
end
