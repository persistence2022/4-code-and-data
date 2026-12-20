function data=continuous_kernel_cache(action,path,signature,data)
switch action
 case 'write'
  assert(strcmp(data.Signature,signature));save(path,'data','-v7');
  fid=fopen([path,'.sha256'],'w');c=onCleanup(@()fclose(fid));fwrite(fid,h1_sha256(path),'char');
 case 'read'
  assert(isfile([path,'.sha256']),'continuous:cacheSealMissing','Missing cache content seal.');
  assert(strcmp(strtrim(fileread([path,'.sha256'])),h1_sha256(path)),'continuous:cacheCorrupt','Cache content SHA256 mismatch.');
  x=load(path,'data');data=x.data;
  assert(strcmp(data.Signature,signature),'continuous:cacheStale','Source/input/config/environment signature mismatch.');
  assert(data.Complete,'continuous:cacheIncomplete','Incomplete field checkpoint.');
 otherwise,error('continuous:cacheAction','Unknown cache action.');
end
end
