function baseline = run_w90_scdm_reference(mlwf, w90_command)
%RUN_W90_SCDM_REFERENCE Evaluate the SCDM seed with zero Wannier90 iterations.
% Use the same overlap file as the MLWF calculation from this run.

out_dir = fullfile(mlwf.case_dir, 'wannier90_scdm');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
seed = fullfile(out_dir, mlwf.seedname);
copyfile(mlwf.mmn_file, [seed '.mmn'], 'f');
baseline = run_wannier90('WorkingDirectory', mlwf.case_dir, ...
    'OutputDirectory', out_dir, 'SeedName', mlwf.seedname, ...
    'W90Command', w90_command, 'NumIter', 0, 'DisNumIter', 0, ...
    'GenerateMMN', false, 'AddRandomProjections', false, 'WriteUMatrices', true, ...
    'KmeshTol', mlwf.kmesh_tol, 'UseWSDistance', mlwf.use_ws_distance, ...
    'ErrorOnFailure', true);

[U, ~, info] = read_w90_final_gauge(seed, ...
    fullfile(mlwf.case_dir, 'scdm.eig'), fullfile(mlwf.case_dir, 'scdm.in'));
checkpoint = load(fullfile(mlwf.case_dir, 'scdm_checkpoint.mat'), 'Amn');
assert(numel(checkpoint.Amn) == info.nk, 'SCDM checkpoint and Wannier90 k counts differ.');
baseline.projector_residual_by_k = zeros(info.nk, 1);
for ik = 1:info.nk
    A = checkpoint.Amn{ik};
    assert(isequal(size(A), [info.M, info.J]) && ...
        norm(A'*A-eye(info.J), 'fro') < 5e-7, 'Invalid SCDM gauge at k=%d.', ik);
    gauge = U(:, :, ik);
    baseline.projector_residual_by_k(ik) = norm(gauge - A*(A'*gauge), 'fro');
end
assert(max(baseline.projector_residual_by_k) < 5e-7, ...
    'Wannier90 zero-iteration subspace differs from the SCDM seed.');
baseline_metadata = read_w90_run_metadata(seed);
mlwf_metadata = read_w90_run_metadata(fullfile(mlwf.output_dir, mlwf.seedname));
spread = [baseline_metadata.spread_total_A2; mlwf_metadata.spread_total_A2];
assert(all(isfinite(spread)), 'Cannot extract both Wannier90 spreads from the WOUT files.');
baseline.spread = table({'W90-SCDM'; 'SCDM+MLWF'}, spread, ...
    'VariableNames', {'method', 'spread_total_A2'});
end
