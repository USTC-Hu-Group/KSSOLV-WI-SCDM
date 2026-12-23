function [nx, ny, nz, nband, raw, is_soc] = wi_read_unk_data(filename, ik)
%WI_READ_UNK_DATA Read one periodic wavefunction block, without normalizing.
% Keep UNK's band-major, grid-major, spin-interleaved real/imaginary order.
fid = fopen(filename, 'r', 'ieee-le');
if fid < 0
    error('wi_read_unk_data:OpenFailed', 'Cannot open %s.', filename);
end
cleanup = onCleanup(@() fclose(fid));

if ~endsWith(filename, '.bin')
    header = fscanf(fid, '%d', 5);
    if numel(header) ~= 5
        error('wi_read_unk_data:InvalidHeader', 'Invalid UNK header in %s.', filename);
    end
    nx = header(1); ny = header(2); nz = header(3); nband = header(5);
    is_soc = endsWith(filename, '.NC');
    raw = fscanf(fid, '%g');
    return
end

% WI01, written by write_UNK_files. Check the entire file before using
% even the first k-point, so a partial NSCF export cannot look complete.
header = fread(fid, 7, 'uint32');
if numel(header) ~= 7 || header(1) ~= hex2dec('57493031') || ...
        any(header(2:6) < 1) || ~ismember(header(7), [1 2])
    error('wi_read_unk_data:InvalidHeader', 'Invalid wavefunction cache: %s.', filename);
end
nx = header(2); ny = header(3); nz = header(4);
nk = header(5); nband = header(6); is_soc = header(7) == 2;
if ik < 1 || ik > nk || ik ~= fix(ik)
    error('wi_read_unk_data:BadKpoint', 'k=%d outside 1:%d in %s.', ik, nk, filename);
end
offset = ftell(fid);
count = 2 * header(7) * nx * ny * nz * nband;
if fseek(fid, 0, 'eof') ~= 0 || ftell(fid) ~= offset + 8 * count * nk || ...
        fseek(fid, offset + 8 * count * (ik - 1), 'bof') ~= 0
    error('wi_read_unk_data:InvalidSize', 'Incomplete or invalid wavefunction cache: %s.', filename);
end
raw = fread(fid, count, 'double');
if numel(raw) ~= count
    error('wi_read_unk_data:ReadFailed', 'Cannot read k=%d from %s.', ik, filename);
end
end
