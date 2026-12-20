function digest=h1_sha256(path)
fid=fopen(path,'rb');assert(fid>=0,'h1:hashOpen','Cannot open %s.',path);
c=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1048576,'*uint8');if isempty(bytes),break;end;md.update(bytes);
end
v=typecast(md.digest(),'uint8');digest=lower(reshape(dec2hex(v,2).',1,[]));
end
