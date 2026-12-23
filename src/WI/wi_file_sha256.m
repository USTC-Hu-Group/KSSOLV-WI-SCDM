function digest=wi_file_sha256(filename)
%WI_FILE_SHA256 Streaming input provenance, including large MMN if requested.
fid=fopen(filename,'rb');
if fid<0, error('wi_file_sha256:MissingFile','Missing %s.',filename); end
c=onCleanup(@() fclose(fid)); md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
    bytes=fread(fid,1048576,'*uint8'); md.update(bytes);
end
raw=typecast(md.digest(),'uint8'); digest=lower(reshape(dec2hex(raw,2).',1,[]));
end
