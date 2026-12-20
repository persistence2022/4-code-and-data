function report=validate_direction_certificates(root)
out=fullfile(root,'validation','verification','mechanisms');if ~isfolder(out),mkdir(out);end
old=readtable(fullfile(root,'results','continuous','mechanisms','fixed_amplitude_direction_certificates.csv'),'TextType','string');
B=readtable(fullfile(root,'results','mechanisms','gain_base_grid_metrics.csv'),'TextType','string');
assert(height(old)==4);
cfg=struct('Predictor',struct('SpaceSegments',1,'TIntervalsPerChart',4),'Reference',struct('RMaxLeaves',20000,'JMaxLeaves',20000,'AbsoluteGap',1e-7,'RelativeGap',0));
rows={};strictMatches=0;boundsMatches=0;
for i=1:height(old)
 q=old(i,:);inputName=B.SourceFile(B.ID==q.ID);assert(numel(inputName)==1);
 f=jsondecode(fileread(fullfile(root,'input','gain_control_fields',inputName)));z=baseline_canonical_field(f);
 z.AlphaNumerator=q.Amplification*z.AlphaNumerator;
 R=h1_enclose(z,cfg,'R',true,Inf,[]);assert(R.GapReached&&R.Gap<=1e-7);
 z.C=q.Amplitude*[cosd(q.Rotation_deg),-sind(q.Rotation_deg);sind(q.Rotation_deg),cosd(q.Rotation_deg)]*z.C;
 below=R.Lower-1e-6;above=R.Upper+1e-6;
 lo=certify_field(z,below,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
 hi=certify_field(z,above,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
 relation="unresolved";if lo.J.Decision==1,relation="J<R";elseif hi.J.Decision==-1,relation="J>R";end
 assert(relation==q.CertifiedRelation&&relation~="unresolved");strictMatches=strictMatches+1;
 x=[R.Lower,R.Upper,lo.J.Upper,hi.J.Lower,below,above];
 y=[q.RLower,q.RUpper,q.JCertifiedUpper,q.JStrictWitnessLower,q.BelowThreshold,q.AboveThreshold];
 finite=isfinite(x)&isfinite(y);assert(all(isinf(x)==isinf(y)));
 assert(all(abs(x(finite)-y(finite))<=5e-14*max(1,abs(y(finite)))));boundsMatches=boundsMatches+1;
 row=struct('ID',q.ID,'Amplitude',q.Amplitude,'Rotation_deg',q.Rotation_deg,'Amplification',q.Amplification,'RLower',R.Lower,'RUpper',R.Upper,'RGap',R.Gap,'BelowThreshold',below,'AboveThreshold',above,'JCertifiedUpper',lo.J.Upper,'JStrictWitnessLower',hi.J.Lower,'CertifiedRelation',relation,'PriorRelationMatched',true);
 rows{end+1}=row;
 save(fullfile(out,sprintf('fresh_direction_certificate_%02d.mat',i)),'z','R','lo','hi','row');
 fprintf('Fresh continuous certificate %d/4: %s angle=%g alpha=%g %s\n',i,q.ID,q.Rotation_deg,q.Amplification,relation);
end
T=struct2table(vertcat(rows{:}));writetable(T,fullfile(out,'fresh_direction_certificates.csv'));
report=struct('status','PASS','certificates',height(T),'strict_relations_match',strictMatches,'bounds_match',boundsMatches,'maximum_R_gap',max(T.RGap),'nominal_threshold_offset',1e-6,'effective_thresholds','Each stored binary64 threshold is the actual fl(RLower-1e-6) or fl(RUpper+1e-6).','method','Fresh h1_enclose R plus public norm decider J, without certificate cache reuse.','source_sha256',h1_sha256(fullfile(root,'results','continuous','mechanisms','fixed_amplitude_direction_certificates.csv')),'timestamp_utc',char(datetime('now','TimeZone','UTC')));
fid=fopen(fullfile(out,'fresh_direction_certificate_summary.json'),'w','n','UTF-8');c=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(report,'PrettyPrint',true),'char');disp(report);
end
