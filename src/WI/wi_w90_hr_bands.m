function [bands,hr]=wi_w90_hr_bands(filename,kpath)
%WI_W90_HR_BANDS Existing project's HR degeneracy-only interpolation.
% This does not read wsvec.dat or reproduce W90 use_ws_distance=true.
hr=read_w90_hr(filename);
bands=interpolate_w90_hr(hr,kpath);
end

function hr = read_w90_hr(filename)
fid = fopen(filename, 'r');
if fid < 0
    error('compare_w90_bands:CannotOpenHR', ...
        'Cannot open Wannier90 HR file: %s', filename);
end
cleanup_obj = onCleanup(@() fclose(fid));

comment = fgetl(fid); %#ok<NASGU>
num_wann = str2double(strtrim(fgetl(fid)));
nrpts = str2double(strtrim(fgetl(fid)));
if ~isfinite(num_wann) || ~isfinite(nrpts)
    error('compare_w90_bands:BadHRHeader', ...
        'Cannot parse num_wann/nrpts from %s.', filename);
end

degen = zeros(1, 0);
while numel(degen) < nrpts
    line = fgetl(fid);
    if ~ischar(line)
        error('compare_w90_bands:BadHRDegeneracy', ...
            'Unexpected end of file while reading degeneracies.');
    end
    degen = [degen, sscanf(line, '%d').']; %#ok<AGROW>
end
degen = double(degen(1:nrpts));

data = textscan(fid, '%d %d %d %d %d %f %f');
num_rows = numel(data{1});
expected_rows = num_wann * num_wann * nrpts;
if num_rows ~= expected_rows
    error('compare_w90_bands:BadHRBody', ...
        'Expected %d HR matrix rows but found %d in %s.', ...
        expected_rows, num_rows, filename);
end

H_R = complex(zeros(num_wann, num_wann, nrpts));
R_vectors = zeros(nrpts, 3);
block_size = num_wann * num_wann;
for ir = 1:nrpts
    rows = (ir - 1) * block_size + (1:block_size);
    first_row = rows(1);
    R_vectors(ir, :) = [data{1}(first_row), data{2}(first_row), data{3}(first_row)];
    for row = rows
        m = data{4}(row);
        n = data{5}(row);
        H_R(m, n, ir) = complex(data{6}(row), data{7}(row)) / degen(ir);
    end
end

hr = struct();
hr.num_wann = num_wann;
hr.nrpts = nrpts;
hr.degen = degen;
hr.R_vectors = R_vectors;
hr.H_R = H_R;
end

function bands = interpolate_w90_hr(hr, k_path)
nk = size(k_path, 1);
bands = zeros(nk, hr.num_wann);
phase_matrix = exp(1i * 2 * pi * (k_path * hr.R_vectors.'));

for ik = 1:nk
    Hk = complex(zeros(hr.num_wann, hr.num_wann));
    for ir = 1:hr.nrpts
        Hk = Hk + phase_matrix(ik, ir) * hr.H_R(:, :, ir);
    end
    Hk = (Hk + Hk') / 2;
    bands(ik, :) = sort(real(eig(Hk))).';
end
end

