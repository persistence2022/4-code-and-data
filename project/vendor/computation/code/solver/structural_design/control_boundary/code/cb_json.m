function cb_json(path,value)
parent=fileparts(path);if ~isfolder(parent),mkdir(parent);end
tmp=[char(path) '.tmp'];fid=fopen(tmp,'w','n','UTF-8');assert(fid>0);
c=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));clear c
movefile(tmp,path,'f');
end
