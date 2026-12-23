function meta=read_w90_run_metadata(seed)
%READ_W90_RUN_METADATA Report unknown values as NaN, never infer convergence.
meta=struct('converged',false,'convergence_status','unknown','iterations',NaN, ...
    'spread_total_A2',NaN,'software_version','unknown','total_time_seconds',NaN, ...
    'wout_file',[seed '.wout']);
if ~isfile(meta.wout_file), return; end
meta.dis_iterations=NaN; meta.dis_num_iter=200; meta.dis_converged=false;
if isfile([seed '.win'])
    win=regexprep(fileread([seed '.win']),'[!#][^\r\n]*','');
    v=regexp(win,'(?mi)^\s*dis_num_iter\s*[=:]\s*(\d+)','tokens','once');
    if ~isempty(v), meta.dis_num_iter=str2double(v{1}); end
end
s=fileread(meta.wout_file);
v=regexp(s,'(?mi)(?:Release:|Wannier90\s*[:v]*)\s*([0-9]+\.[0-9]+[^\s|]*)','tokens','once');
if ~isempty(v), meta.software_version=v{1}; end
% Restrict to last localization run; disentanglement alone is insufficient.
starts=regexp(s,'(?mi)^\s*Initial State\s*$');
if ~isempty(starts), s=s(starts(end):end); end
% MATLAB regexp defaults to dotall: ^.*... on every line can rescan the
% entire suffix quadratically when a long, unconverged run lacks the marker.
% Search the literal marker directly, keeping the same convergence policy.
conv=contains(lower(s),'wannierisation convergence criteria satisfied');
if conv, meta.converged=true; meta.convergence_status='converged'; end
if contains(lower(s),'maximum number of wannierisation') || ...
        contains(lower(s),'wannierisation convergence criteria not satisfied')
    meta.converged=false;
    meta.convergence_status='iteration-limit';
end
meta.normal_end=contains(lower(s),'all done: wannier90 exiting');
if ~meta.normal_end || contains(lower(s),'exiting.......') || contains(lower(s),'error:')
    meta.converged=false; meta.convergence_status='abnormal-or-incomplete';
end
v=regexp(s,'(?m)^\s*(\d+)\s+[^\r\n]*<--\s*CONV','tokens');
if ~isempty(v), meta.iterations=str2double(v{end}{1}); end
% DIS iterations precede Initial State, so inspect the complete output.
whole=fileread(meta.wout_file);
meta.dis_converged=contains(lower(whole),'disentanglement convergence criteria satisfied');
v=regexp(whole,'(?m)^\s*(\d+)\s+[^\r\n]*<--\s*DIS','tokens');
if ~isempty(v), meta.dis_iterations=str2double(v{end}{1});
elseif meta.dis_num_iter==0, meta.dis_iterations=0; end
final=regexp(s,'(?mi)^\s*Final State\s*$');
if ~isempty(final)
    fs=s(final(end):end);
    v=regexp(fs,'Omega\s+Total\s*=\s*([-+\d.EeDd]+)','tokens','once');
    unit=regexp(fs,'(?mi)^\s*(?:Final\s+)?Spreads?\s*\(([^)]+)\)','tokens','once');
    if ~isempty(v) && ~isempty(unit)
        factor=NaN; u=lower(strrep(unit{1},' ',''));
        if ismember(u,{'ang^2','angstrom^2','angstroms^2'}), factor=1; end
        if ismember(u,{'bohr^2','a.u.^2','au^2'}), factor=0.529177210903^2; end
        meta.spread_total_A2=str2double(regexprep(v{1},'[dD]','e'))*factor;
    end
end
v=regexp(s,'Total Execution Time\s*[:=]?\s*([\d.Ee+\-]+)','tokens','once');
if ~isempty(v), meta.total_time_seconds=str2double(v{1}); end
end
