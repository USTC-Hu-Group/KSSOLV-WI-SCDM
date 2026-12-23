function E = read_w90_eigenvalues(filename, nb, nk)
%READ_W90_EIGENVALUES Strict indexed reader; rejects duplicates and missing rows.
fid = fopen(filename,'r');
if fid<0, error('read_w90_eigenvalues:MissingFile','Cannot open %s.',filename); end
c = onCleanup(@() fclose(fid));
v = fscanf(fid,'%f',[3 Inf]).';
tail=strtrim(fread(fid,'*char').');
if ~isempty(tail) || size(v,1)~=nb*nk || any(~isfinite(v(:))) || ...
        any(v(:,1)<1 | v(:,1)>nb | v(:,1)~=round(v(:,1))) || ...
        any(v(:,2)<1 | v(:,2)>nk | v(:,2)~=round(v(:,2)))
    error('read_w90_eigenvalues:BadBody','Invalid indexed eigenvalues in %s.',filename);
end
idx = sub2ind([nb nk],v(:,1),v(:,2));
if numel(unique(idx))~=nb*nk
    error('read_w90_eigenvalues:Duplicate','Duplicate/missing band,k pairs in %s.',filename);
end
E = zeros(nb,nk); E(idx)=v(:,3);
end
