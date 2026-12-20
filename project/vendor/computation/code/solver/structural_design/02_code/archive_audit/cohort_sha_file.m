function value=cohort_sha_file(path)
fid=fopen(path,'rb');assert(fid>=0,'cohort:FileAccess','Cannot read hash input.');cleanup=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
