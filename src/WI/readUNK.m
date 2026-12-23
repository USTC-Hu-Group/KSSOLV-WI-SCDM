function [Unk,nx,ny,nz] = readUNK(k)

fname = sprintf('UNK%05d.1',k);
if ~isfile(fname)
    cache = fullfile('UNK_cache', 'wavefunctions.bin');
    if isfile(cache)
        fname = cache;
    elseif isfile(fullfile('tmp', cache))
        fname = fullfile('tmp', cache);
    else
        fname = fullfile('tmp', fname);
    end
end
[nx,ny,nz,nband,Unk,is_soc] = wi_read_unk_data(fname,k);
if is_soc
    error('readUNK:SpinorUnsupported', 'readUNK only supports scalar wavefunctions.');
end
Unk = Unk(1:2:end) + 1i*Unk(2:2:end);
Unk = reshape(Unk,[nx*ny*nz,nband]);
for g = 1 : nband
    Unk(:,g) = Unk(:,g) / norm(Unk(:,g));
end
end
