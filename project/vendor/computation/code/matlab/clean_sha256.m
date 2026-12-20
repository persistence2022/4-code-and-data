function hash=clean_sha256(path)
fid=fopen(path,'rb');assert(fid>=0,'Clean:File','Missing input %s',path);c=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,1048576,'*uint8');if ~isempty(b),md.update(b);end,end
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
