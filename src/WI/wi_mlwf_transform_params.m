function params=wi_mlwf_transform_params(E,varargin)
%WI_MLWF_TRANSFORM_PARAMS Resolve shared f parameters with explicit provenance.
p=inputParser; p.PartialMatching=false;
addParameter(p,'TransformN',0.5);
addParameter(p,'TransformA',[]);
addParameter(p,'TransformEpsilon',[]); % E_c, absolute eV, legacy name
addParameter(p,'TransformTopBand',[]);
addParameter(p,'CutoffSource','coarse-grid');
addParameter(p,'ReferenceEigenvaluesEV',[]);
addParameter(p,'TransformParams',[]);
parse(p,varargin{:}); o=p.Results;
if ~isempty(o.TransformParams)
    params=o.TransformParams;
    wi_scdm_f_transform(E,params); % validates n,a,epsilon
    if ~isfield(params,'parameter_sources')
        params.parameter_sources=struct('n','supplied struct','a','supplied struct','E_c','supplied struct');
    end
    if ~isfield(params,'cutoff_source'), params.cutoff_source='supplied-struct'; end
    if ~isfield(params,'reference_assisted')
        params.reference_assisted=strcmp(params.cutoff_source,'reference-assisted');
    end
    params.E_c_eV=params.epsilon;
    return;
end
source=validatestring(o.CutoffSource,{'coarse-grid','reference-assisted','explicit'});
cut=o.TransformEpsilon;
if ~isempty(cut)
    source='explicit';
elseif strcmp(source,'reference-assisted')
    validateattributes(o.ReferenceEigenvaluesEV,{'numeric'},{'nonempty','real','finite'});
    cut=max(o.ReferenceEigenvaluesEV(:));
elseif strcmp(source,'explicit')
    error('wi_mlwf_transform_params:MissingCutoff','Explicit cutoff needs TransformEpsilon (absolute eV).');
end
params=wi_scdm_f_params(E,'TransformN',o.TransformN,'TransformA',o.TransformA, ...
    'TransformEpsilon',cut,'TransformTopBand',o.TransformTopBand);
a_source='coarse-grid top-band span (legacy flat-band fallback)';
if ~isempty(o.TransformA), a_source='explicit'; end
n_source='explicit'; top_source='explicit';
if ismember('TransformN',p.UsingDefaults), n_source='legacy default 0.5'; end
if isempty(o.TransformTopBand), top_source='original M'; end
params.parameter_sources=struct('n',n_source, ...
    'a',a_source,'E_c',source,'top_band',top_source);
params.cutoff_source=source;
params.E_c_eV=params.epsilon;
params.reference_assisted=strcmp(source,'reference-assisted');
end
