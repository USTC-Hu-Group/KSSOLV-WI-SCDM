function result=run_wi_mlwf_f(seed,eig_file,scdm_input,kpath,efermi,varargin)
%RUN_WI_MLWF_F Final MLWF gauge + existing f/FFT/inverse, with paired control.
% efermi Hartree; original eig and TransformEpsilon absolute eV.
p=inputParser; p.KeepUnmatched=true; p.PartialMatching=false;
addParameter(p,'OutputDirectory',fullfile(pwd,'results','wi_mlwf_f'));
addParameter(p,'System','unspecified');
addParameter(p,'ConfigurationID','unspecified');
addParameter(p,'RequireConverged',true);
parse(p,varargin{:}); o=p.Results;
out=char(o.OutputDirectory);
if isfolder(out)
    error('run_wi_mlwf_f:OutputExists','Choose a new output directory: %s.',out);
end
mkdir(out); fid=fopen(fullfile(out,'run.log'),'w'); c=onCleanup(@() fclose(fid));
fprintf(fid,'SCDM+MLWF-f start; MATLAB %s\n',version);
timer=tic;
try
    t=tic; [U,E,gauge]=read_w90_final_gauge(seed,eig_file,scdm_input); gauge_time=toc(t);
    mlwf=read_w90_run_metadata(seed);
    if o.RequireConverged && ~mlwf.converged
        error('run_wi_mlwf_f:UnconfirmedConvergence', ...
            'MLWF convergence is not confirmed by %s (%s). Inspect W90 output.',mlwf.wout_file,mlwf.convergence_status);
    end
    if o.RequireConverged && gauge.disentangled && isfield(mlwf,'dis_num_iter') && ...
            mlwf.dis_num_iter>0 && ~mlwf.dis_converged
        error('run_wi_mlwf_f:UnconfirmedDisentanglement','Iterated disentanglement did not report convergence.');
    end
    args={}; names=fieldnames(p.Unmatched);
    for i=1:numel(names), args=[args {names{i} p.Unmatched.(names{i})}]; end %#ok<AGROW>
    params=wi_mlwf_transform_params(E,args{:});
    inputs={ [seed '.win'],[seed '.eig'],[seed '_u.mat'],[seed '.wout'],eig_file,scdm_input};
    if gauge.disentangled, inputs{end+1}=[seed '_u_dis.mat']; end
    fingerprints=cell(size(inputs));
    for i=1:numel(inputs), fingerprints{i}=wi_file_sha256(inputs{i}); end
    % Keep reproducible input on an inverse failure as well as on success.
    save(fullfile(out,'final_gauge.mat'),'U','E','gauge','-v7.3');
    save(fullfile(out,'interpolation_input.mat'),'params','kpath','efermi','-v7.3');
    t=tic; [plain,HR,plain_info]=wi_gauge_bands(U,E,gauge,kpath,efermi,[]); plain_time=toc(t);
    t=tic; [bands,HfR,info]=wi_gauge_bands(U,E,gauge,kpath,efermi,params); f_time=toc(t);
    result=struct('method','wi-mlwf-f','control_method','mlwf-same-engine', ...
        'system',o.System,'configuration_id',o.ConfigurationID, ...
        'bands',bands,'control_bands',plain,'kpath',kpath, ...
        'efermi_hartree',efermi,'energy_unit','eV relative to common DFT E_F', ...
        'gauge_info',gauge,'mlwf',mlwf,'transform_params',params, ...
        'interpolation_info',info,'control_info',plain_info, ...
        'spread_total_A2',mlwf.spread_total_A2, ...
        'control_spread_total_A2',mlwf.spread_total_A2, ...
        'timing',struct('gauge_read',gauge_time,'physical_interpolation',plain_time, ...
        'transformed_interpolation',f_time,'postprocess_total',toc(timer), ...
        'wannier90_reported_total',mlwf.total_time_seconds), ...
        'matlab_version',version,'source_files',{{[seed '.win'],[seed '.eig'], ...
        [seed '_u.mat'],[seed '_u_dis.mat'],[seed '.wout'],eig_file,scdm_input}});
    result.input_provenance=struct('files',{inputs},'sha256',{fingerprints});
    for i=1:numel(inputs)
        if ~strcmp(fingerprints{i},wi_file_sha256(inputs{i}))
            error('run_wi_mlwf_f:InputChanged','Input changed during interpolation: %s.',inputs{i});
        end
    end
    save(fullfile(out,'hamiltonians.mat'),'HR','HfR','-v7.3');
    save(fullfile(out,'result.mat'),'result','-v7.3');
    writematrix([kpath bands],fullfile(out,'bands_eV.csv'));
    writematrix([kpath plain],fullfile(out,'control_bands_eV.csv'));
    fj=fopen(fullfile(out,'parameters.json'),'w'); fprintf(fj,'%s',jsonencode(params,PrettyPrint=true)); fclose(fj);
    for i=1:numel(result.source_files)
        file=result.source_files{i};
        if isfile(file)
            [~,n,e]=fileparts(file); copyfile(file,fullfile(out,[num2str(i) '_' n e]));
        end
    end
    fprintf(fid,'PASS gauge max ||U''U-I||_F=%.16g; cutoff=%g eV source=%s\n', ...
        max(gauge.orthonormality_error),params.epsilon,params.cutoff_source);
    fprintf(fid,'PASS inverse policy=%s; roundoff_accepted_queries=%d; max_residual=%.17g eV; max_residual/tolerance=%.8g\n', ...
        info.inverse_summary.policy,info.inverse_summary.roundoff_accepted_query_count, ...
        info.inverse_summary.max_residual_eV,info.inverse_summary.max_residual_over_tolerance);
    fprintf(fid,'SUCCESS postprocess_total=%.6g s\n',result.timing.postprocess_total);
catch err
    fprintf(fid,'FAILED %s\n%s\n',err.identifier,getReport(err,'extended','hyperlinks','off'));
    rethrow(err);
end
end
