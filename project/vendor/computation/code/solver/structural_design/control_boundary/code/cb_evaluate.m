function out=cb_evaluate(model,sections,ids,cfg,p,final)
clock=tic;stableProtocol=p;stableProtocol.CacheFolder='';stableProtocol.TraceFolder='';
key=localHash(jsonencode(cb_serializable(struct('Config',cfg,'SectionIDs',ids(:).','Catalogue',sections,'Model',model,'Protocol',stableProtocol,'EvaluatorSHA256',cohort_sha_file(which('cb_evaluate_uncached')),'CertifierSHA256',cohort_sha_file(which('cb_certify'))))));
cached=false;file='';
if ~final&&~isempty(p.CacheFolder)
 if ~isfolder(p.CacheFolder),mkdir(p.CacheFolder);end
 file=fullfile(p.CacheFolder,[key '.mat']);marker=[file '.json'];
 if isfile(marker)
  seal=jsondecode(fileread(marker));assert(strcmp(seal.Key,key)&&strcmpi(cohort_sha_file(file),seal.SHA256));
  value=load(file,'out');out=value.out;cached=true;
 end
end
if ~cached
 out=cb_evaluate_uncached(model,sections,ids,cfg,p,final);out.UncachedSeconds=out.Seconds;
 if ~isempty(file)
  save(file,'out','-v7');cb_json([file '.json'],struct('Key',key,'SHA256',cohort_sha_file(file)));
 end
end
out.CacheHit=cached;out.Seconds=toc(clock);
if ~isempty(p.TraceFolder)
 if ~isfolder(p.TraceFolder),mkdir(p.TraceFolder);end
 k=numel(dir(fullfile(p.TraceFolder,'trace_*.mat')))+1;
 trace=struct('SectionIDs',ids,'Final',final,'ActiveMask',p.ActiveMask,'ConstraintTable',out.ConstraintTable,'GroupConstraintValues',out.GroupConstraintValues,'GroupRatio',out.GroupRatio,'GroupGoverning',out.GroupGoverning,'Mass_kg',out.Mass_kg,'SearchAccepted',out.OptimizationAcceptable,'FinalActiveAccepted',out.Feasible,'CacheHit',cached,'UncachedSeconds',out.UncachedSeconds,'Seconds',out.Seconds,'CacheKey',key,'EvaluationStage',out.EvaluationStage,'Diagnostics',out.Diagnostics);
 trace.MemberEndCounts=struct('Bounds',out.MemberEndStability.BoxEvaluations,'Points',out.MemberEndStability.PointEvaluations,'Reason',out.MemberEndStability.StopReason);
 if ~isempty(fieldnames(out.DirectionCertificate))
  trace.DirectionSummary=out.DirectionCertificate.Summary;
 end
 fileTrace=fullfile(p.TraceFolder,sprintf('trace_%03d.mat',k));assert(~isfile(fileTrace),'CB:TraceExists','Trace index cannot overwrite prior evidence.');save(fileTrace,'trace','-v7');
end
end
function v=localHash(text)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(text,'UTF-8'));v=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
