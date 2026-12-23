function result=run_four_method_benchmark(case_dir,varargin)
%RUN_FOUR_METHOD_BENCHMARK Four matched FFT methods + separate legacy HR result.
% Does not modify case err.txt, W90 outputs or any previous benchmark.
p=inputParser; p.PartialMatching=false; p.KeepUnmatched=true;
addParameter(p,'W90Directory','wannier90_mlwf_f');
addParameter(p,'SeedName','wannier90');
addParameter(p,'OutputDirectory','');
addParameter(p,'System','unspecified');
addParameter(p,'ConfigurationID','unspecified');
addParameter(p,'ReferenceBandStart',1,@(x) isscalar(x) && x>=1 && x==round(x));
addParameter(p,'BandErrorMode','');
addParameter(p,'Nu',1);
addParameter(p,'Tau',0.1);
addParameter(p,'SpreadAuditFile',''); % produced by tools/audit_mlwf_f_spreads.py
addParameter(p,'RequireConverged',true);
addParameter(p,'CoarseGaugeToleranceEV',5e-6,@(x) isscalar(x) && isfinite(x) && x>=0);
addParameter(p,'ExpectedSpinors',[]);
parse(p,varargin{:}); o=p.Results;
case_dir=char(case_dir); old=pwd; cleanup=onCleanup(@() cd(old)); cd(case_dir); case_dir=pwd;
if isempty(o.OutputDirectory)
    out=fullfile(case_dir,'results',['four_method_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
else
    out=absolute(o.OutputDirectory,case_dir);
end
if isfolder(out), error('run_four_method_benchmark:OutputExists','Output exists: %s.',out); end
mkdir(out); diary(fullfile(out,'benchmark.log')); logcleanup=onCleanup(@() diary('off'));
total=tic;
try
fprintf('START four-method benchmark: %s\n',out);
data=load('nscf_checkpoint.mat','crystal','metadata');
ref=load('nscf_path_checkpoint.mat','energyBands');
[kpath,dist]=wi_build_k_path(data.metadata.path_kpoints);
efermi=data.crystal.efermi; lattice=data.crystal.supercell;
seed=fullfile(absolute(o.W90Directory,case_dir),char(o.SeedName));
args={}; names=fieldnames(p.Unmatched);
for i=1:numel(names), args=[args {names{i} p.Unmatched.(names{i})}]; end %#ok<AGROW>
% Reference is only forwarded when reference-assisted was explicitly requested.
source='coarse-grid';
for i=1:2:numel(args), if strcmpi(args{i},'CutoffSource'), source=args{i+1}; end; end
if strcmpi(source,'reference-assisted')
    args=[args {'ReferenceEigenvaluesEV',ref.energyBands*27.211386246}];
end
pair=run_wi_mlwf_f(seed,'scdm.eig','scdm.in',kpath,efermi, ...
    'OutputDirectory',fullfile(out,'wi_mlwf_f'),'System',o.System, ...
    'ConfigurationID',o.ConfigurationID,'RequireConverged',o.RequireConverged,args{:});
g=pair.gauge_info; params=pair.transform_params; J=g.J;
if ~isempty(g.excluded_band_indices)
    error('run_four_method_benchmark:UnmatchedBandSpaces', ...
        'Final MLWF excluded bands require a separately matched SCDM construction. Use run_wi_mlwf_f for the MLWF pair; refusing an unmatched four-method comparison.');
end
if ~isempty(o.ExpectedSpinors) && g.spinors~=logical(o.ExpectedSpinors)
    error('run_four_method_benchmark:Spinors','Unexpected spinor flag for requested material.');
end
f=load(fullfile(out,'wi_mlwf_f','hamiltonians.mat'),'HR','HfR');
saved=load(fullfile(out,'wi_mlwf_f','final_gauge.mat'),'U','E');
% C + A on real materials: final gauge physical nodes vs project HR nodes.
[physical_nodes,~,~]=wi_gauge_bands(saved.U,saved.E,g,g.kpoints,efermi,[]);
[hr_nodes,hr]=wi_w90_hr_bands([seed '_hr.dat'],g.kpoints);
hr_nodes=hr_nodes-efermi*27.211386246;
coarse_error=max(abs(physical_nodes-hr_nodes),[],'all');
gauge_hr_check=wi_validate_w90_hr(hr,f.HR,saved.E,g,coarse_error,o.CoarseGaugeToleranceEV);
gauge_hr_check.hr_file=[seed '_hr.dat'];
gauge_hr_check.hr_sha256=wi_file_sha256([seed '_hr.dat']);
save(fullfile(out,'gauge_hr_validation.mat'),'gauge_hr_check');
fid=fopen(fullfile(out,'gauge_hr_validation.json'),'w');
fprintf(fid,'%s',jsonencode(gauge_hr_check,PrettyPrint=true)); fclose(fid);
fprintf('Gauge-HR: raw component %.8g / %.8g eV; coarse bands %.8g / %.8g eV.\n', ...
    gauge_hr_check.max_raw_component_error_eV,gauge_hr_check.raw_component_tolerance_eV, ...
    coarse_error,gauge_hr_check.effective_coarse_tolerance_eV);
if ~gauge_hr_check.accepted
    error('run_four_method_benchmark:GaugeHRMismatch', ...
        ['Final gauge/HR inconsistency: raw component %.8g >? %.8g eV, ' ...
        'coarse bands %.8g >? %.8g eV. Inspect gauge_hr_validation.json; ' ...
        'do not bypass a coefficient mismatch by raising the band tolerance.'], ...
        gauge_hr_check.max_raw_component_error_eV,gauge_hr_check.raw_component_tolerance_eV, ...
        coarse_error,gauge_hr_check.effective_coarse_tolerance_eV);
end
no_f_check=wi_validate_no_transform_limit(saved.U,saved.E,g,efermi,physical_nodes,f.HR);
no_f_error=no_f_check.exact_grid_reconstruction_eV;
fid=fopen(fullfile(out,'no_transform_validation.json'),'w');
fprintf(fid,'%s',jsonencode(no_f_check,PrettyPrint=true));fclose(fid);
assert(no_f_check.accepted,'No-transform limit failed; inspect no_transform_validation.json.');
t=tic; [s,SR]=compute_scdm_only_bands('scdm.amn','scdm.eig','scdm.in',kpath,efermi); st=toc(t);
t=tic; [sf,SfR]=compute_scdm_only_bands('scdm.amn','scdm.eig','scdm.in', ...
    kpath,efermi,'Method','wi-scdm-f','TransformParams',params); sft=toc(t);
t=tic; [native,~]=wi_w90_hr_bands([seed '_hr.dat'],kpath); nt=toc(t);
native=native-efermi*27.211386246;
reference=ref.energyBands;
if size(reference,2)==size(kpath,1), reference=reference.';
elseif size(reference,1)~=size(kpath,1), error('run_four_method_benchmark:ReferenceShape','Reference path shape mismatch.'); end
reference_all_hartree=reference;
sel=o.ReferenceBandStart+(0:J-1);
if max(sel)>size(reference,2), error('run_four_method_benchmark:ReferenceBands','Not enough reference bands.'); end
reference=(reference(:,sel)-efermi)*27.211386246;
mode=char(o.BandErrorMode);
if isempty(mode), mode=data.metadata.band_error_mode; end
labels={'wi-scdm','wi-scdm-f','mlwf-same-engine','wi-mlwf-f','mlwf-legacy-hr'};
values={s,sf,pair.control_bands,pair.bands,native};
stage=[st sft pair.timing.physical_interpolation pair.timing.transformed_interpolation nt];
omega_s=NaN; spread_source='missing audited W90 SCDM spread';
spread_audit=struct();
if ~isempty(o.SpreadAuditFile)
    spread_audit=jsondecode(fileread(o.SpreadAuditFile));
    for i=1:numel(spread_audit.files)
        entry=spread_audit.files(i);
        if ~strcmp(wi_file_sha256(entry.path),entry.sha256)
            error('run_four_method_benchmark:SpreadProvenance','Spread input changed: %s.',entry.path);
        end
    end
    if ~strcmp(spread_audit.mlwf_wout_sha256,wi_file_sha256([seed '.wout'])) || ...
            ~strcmp(spread_audit.scdm_amn_sha256,wi_file_sha256('scdm.amn')) || ...
            ~strcmp(spread_audit.ratio_status,'same_definition')
        error('run_four_method_benchmark:SpreadProvenance','Incompatible spread audit.');
    end
    omega_s=spread_audit.scdm_total_A2; spread_source=char(o.SpreadAuditFile);
    if abs(spread_audit.mlwf_total_A2-pair.spread_total_A2)>1e-6
        error('run_four_method_benchmark:SpreadMismatch','MLWF spread parser disagrees with audited MV result.');
    end
end
omegas=[omega_s omega_s pair.spread_total_A2 pair.spread_total_A2 pair.spread_total_A2];
rows=[]; metrics=cell(1,5);
err_file=fullfile(out,'err.txt');
stage_timing=struct();
if isfile('stage_timing.mat'), timed=load('stage_timing.mat','timing'); stage_timing=timed.timing; end
for i=1:5
    basis='MLWF'; if i<=2, basis='SCDM'; end
    kind='physical'; if ismember(i,[2 4]), kind='auxiliary_transformed'; end
    engine='centered-FFT-Nyquist'; if i==5, engine='legacy-HR-degeneracy-only'; end
    extra=struct('benchmark_system',o.System,'configuration_id',o.ConfigurationID, ...
        'benchmark_source_case_directory',case_dir,'benchmark_efermi_hartree',efermi, ...
        'basis_kind',basis,'hamiltonian_kind',kind,'benchmark_interpolation_engine',engine, ...
        'spread_total_A2',omegas(i),'spread_definition','Wannier90_Marzari_Vanderbilt', ...
        'spread_source',spread_source,'transform_enabled',ismember(i,[2 4]), ...
        'transform_n',params.n,'transform_a_eV',params.a,'transform_cutoff_eV',params.epsilon, ...
        'transform_cutoff_source',params.cutoff_source,'transform_parameter_sources',params.parameter_sources, ...
        'mlwf_convergence_status',pair.mlwf.convergence_status,'mlwf_iterations',pair.mlwf.iterations, ...
        'gauge_hr_validation',gauge_hr_check, ...
        'timing_interpolation_seconds',stage(i),'timing_case_stages_seconds',stage_timing, ...
        'software_matlab',version,'software_wannier90',pair.mlwf.software_version);
    if i>2, extra.spread_source=[seed '.wout']; end
    if i==4
        extra.transform_inverse_diagnostics=pair.interpolation_info.inverse_summary;
    end
    [mae,mx,rmse,detail]=calculate_err(values{i},reference_all_hartree,data.crystal, ...
        'Method',labels{i},'ReferenceBandStart',o.ReferenceBandStart, ...
        'BandErrorMode',mode,'Nu',o.Nu,'Tau',o.Tau, ...
        'OutputFile',err_file,'RecordMetadata',extra);
    eta=detail.eta;
    metrics{i}=detail;
    row=struct('method',labels{i},'delta_max_eV',mx,'mae_eV',mae,'rmse_eV',rmse, ...
        'eta_eV',eta,'eta_max_eV',detail.eta_max,'spread_total_A2',omegas(i), ...
        'interpolation_seconds',stage(i),'cutoff_source',params.cutoff_source);
    rows=[rows;row]; %#ok<AGROW>
    folder=fullfile(out,strrep(labels{i},'-','_')); if ~isfolder(folder), mkdir(folder); end
    writematrix([kpath dist reference values{i}],fullfile(folder,'bands_reference_eV.csv'));
end
hrlist={SR,SfR,f.HR,f.HfR};
for i=1:4
    decay=wi_hamiltonian_decay(hrlist{i},g.kgrid_dims,lattice);
    kind='physical'; if ismember(i,[2 4]), kind='auxiliary_transformed'; end
    writetable(decay,fullfile(out,sprintf('%s_%s_decay.csv',labels{i},kind)));
end
table4=struct2table(rows(1:4)); writetable(table4,fullfile(out,'four_methods.csv'));
writetable(struct2table(rows(5)),fullfile(out,'legacy_hr_separate.csv'));
% Positive gain means improved eta; difference of gains tests complementarity.
eta=[rows.eta_eV]; effects=struct('f_gain_SCDM',eta(1)-eta(2), ...
    'f_gain_MLWF',eta(3)-eta(4),'MLWF_gain_plain',eta(1)-eta(3), ...
    'MLWF_gain_f',eta(2)-eta(4),'interaction_eta_eV',(eta(3)-eta(4))-(eta(1)-eta(2)), ...
    'interpretation','Positive interaction means a larger f gain in this MLWF gauge; one configuration is not general evidence.');
result=struct('system',o.System,'configuration_id',o.ConfigurationID, ...
    'rows',rows,'metrics',{metrics},'effects',effects,'gauge_info',g, ...
    'MLWF',pair.mlwf,'transform_params',params,'reference_band_indices',sel, ...
    'band_error_mode',mode,'Nu',o.Nu,'Tau',o.Tau,'efermi_hartree',efermi, ...
    'coarse_gauge_hr_error_eV',coarse_error, ...
    'coarse_gauge_hr_tolerance_eV',gauge_hr_check.effective_coarse_tolerance_eV, ...
    'gauge_hr_validation',gauge_hr_check, ...
    'no_transform_error_eV',no_f_error,'no_transform_tolerance_eV',1e-8, ...
    'SCDM_spread_source',spread_source,'spread_audit',spread_audit, ...
    'software',struct('MATLAB',version,'W90',pair.mlwf.software_version,'KSSOLV',getenv('KSSOLV_VERSION')), ...
    'timing',struct('benchmark_postprocess_seconds',toc(total),'scf_seconds',NaN,'nscf_seconds',NaN, ...
    'scdm_construction_seconds',NaN,'wannier90_seconds',pair.mlwf.total_time_seconds), ...
    'output_directory',out,'err_file',err_file, ...
    'engine_note','Rows 1-4 centered FFT; separate legacy HR uses only degeneracy weights, no wsvec.', ...
    'spread_note','f changes Hamiltonian only; each basis shares one spread. Never mix Cube and MV spreads.');
if isfile('stage_timing.mat')
    timings=load('stage_timing.mat','timing');
    fields=fieldnames(timings.timing);
    for i=1:numel(fields), result.timing.(fields{i})=timings.timing.(fields{i}); end
end
% A full sequential wall total is only available when all stages were measured.
if isfield(spread_audit,'spread_audit_seconds')
    result.timing.spread_audit_seconds=spread_audit.spread_audit_seconds;
else
    result.timing.spread_audit_seconds=NaN;
end
required={'scf_seconds','nscf_seconds','scdm_script_seconds','wannier90_driver_seconds','spread_audit_seconds'};
result.timing.measured_total_seconds=NaN;
if all(isfield(result.timing,required))
    measured=cellfun(@(f) result.timing.(f),required);
    result.timing.measured_total_seconds=sum(measured)+result.timing.benchmark_postprocess_seconds;
end
save(fullfile(out,'benchmark.mat'),'result','-v7.3');
provenance_files={'scdm.amn','scdm.eig','scdm.in','stage_timing.mat','mlwf_f_config.json'};
for i=1:numel(provenance_files)
    if isfile(provenance_files{i}), copyfile(provenance_files{i},fullfile(out,provenance_files{i})); end
end
timing_names=fieldnames(result.timing);
timing_values=cellfun(@(name) result.timing.(name),timing_names);
writetable(table(timing_names,timing_values,'VariableNames',{'stage','seconds'}),fullfile(out,'timing.csv'));
fid=fopen(fullfile(out,'metadata.json'),'w'); fprintf(fid,'%s',jsonencode(result,PrettyPrint=true)); fclose(fid);
copyfile('nscf_path_checkpoint.mat',fullfile(out,'reference_path_checkpoint.mat'));
fprintf('PASS supplied-input A/C: no-f %.6g eV; gauge-HR %.6g eV.\n',no_f_error,coarse_error);
disp(table4);
fprintf('SUCCESS four-method benchmark; error records: %s\n',err_file);
catch err
    fprintf('FAILED %s\n%s\n',err.identifier,getReport(err,'extended','hyperlinks','off'));
    rethrow(err);
end
end
function p=absolute(p,root)
p=char(p);
if ~(startsWith(p,'/') || ~isempty(regexp(p,'^[A-Za-z]:[\\/]','once'))), p=fullfile(root,p); end
end
