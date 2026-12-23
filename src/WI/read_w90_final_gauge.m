function [U, E, info] = read_w90_final_gauge(seed, eig_file, scdm_input, varargin)
%READ_W90_FINAL_GAUGE Recover final Bloch-to-MLWF gauge, never from AMN.
% seed is a full path prefix. E is original [M,nk] eV; U is [M,J,nk].
% W90 3.x _u_dis.mat has packed outer-window rows, not original band rows.
p=inputParser; p.PartialMatching=false;
addParameter(p,'KpointTolerance',1e-8);
addParameter(p,'OrthonormalityTolerance',5e-7);
addParameter(p,'EnergyTolerance',1e-7);
parse(p,varargin{:}); o=p.Results;
fid=fopen(scdm_input,'r');
if fid<0, error('read_w90_final_gauge:MissingInput','Missing %s.',scdm_input); end
c=onCleanup(@() fclose(fid)); h=sscanf(fgetl(fid),'%d'); clear c;
if numel(h)~=3 || any(h<1), error('read_w90_final_gauge:Header','Bad SCDM header.'); end
M=h(1); nk=h(2); J=h(3);
E=read_w90_eigenvalues(eig_file,M,nk);
[k,dims,indices,shift]=read_scdm_uniform_kgrid(scdm_input,nk);
win=fileread([seed '.win']);
% Strip comments before interpreting keywords and blocks.
win=regexprep(win,'[!#][^\r\n]*','');
nb=number(win,'num_bands',NaN); nw=number(win,'num_wann',NaN);
if nw~=J || ~isfinite(nb) || nb< J || nb~=round(nb)
    error('read_w90_final_gauge:Dimensions','WIN and original input dimensions disagree.');
end
excluded=parse_excluded(win);
if any(excluded<1 | excluded>M) || numel(unique(excluded))~=numel(excluded)
    error('read_w90_final_gauge:ExcludedBands','Invalid/duplicate excluded bands.');
end
included=setdiff(1:M,excluded,'stable');
if numel(included)~=nb
    error('read_w90_final_gauge:BandMap', ...
        'num_bands must equal original M minus excluded bands. Supply original unrenumbered scdm.eig.');
end
if number(win,'dis_spheres_num',0)~=0 || logical_value(win,'gamma_only',false)
    error('read_w90_final_gauge:UnsupportedWindow', ...
        'dis_spheres or gamma_only requires checkpoint-specific mapping; refusing an inferred gauge.');
end
kw=block_kpoints(win);
if size(kw,1)~=nk, error('read_w90_final_gauge:Kpoints','WIN must have nk explicit kpoints.'); end
order=match_kpoints(k,kw,o.KpointTolerance);
Eseed=read_w90_eigenvalues([seed '.eig'],nb,nk);
delta=E(included,:)-Eseed(:,order);
if max(abs(delta(:)))>o.EnergyTolerance
    error('read_w90_final_gauge:EigenvalueMismatch', ...
        'Seed eigenvalues do not match original bands/k order/energy zero (max %.3g eV).',max(abs(delta(:))));
end
[rotation,ku,hu]=read_u([seed '_u.mat']);
if ~isequal(hu,[nk J J]), error('read_w90_final_gauge:RotationSize','Invalid _u.mat dimensions.'); end
iu=match_kpoints(k,ku,o.KpointTolerance);
has_dis=nb>J;
if has_dis
    [dis,kd,hd]=read_u([seed '_u_dis.mat']);
    if ~isequal(hd,[nk J nb]), error('read_w90_final_gauge:DisSize','Invalid _u_dis.mat dimensions.'); end
    id=match_kpoints(k,kd,o.KpointTolerance);
elseif isfile([seed '_u_dis.mat'])
    error('read_w90_final_gauge:StaleDisFile','Unexpected _u_dis.mat for isolated bands; remove stale outputs.');
end
lo=number(win,'dis_win_min',min(Eseed(:)));
hi=number(win,'dis_win_max',max(Eseed(:)));
U=complex(zeros(M,J,nk)); orth=zeros(nk,1); rotorth=orth;
window_band_indices=cell(nk,1);
for ik=1:nk
    R=rotation(:,:,iu(ik));
    rotorth(ik)=norm(R'*R-eye(J),'fro');
    if has_dis
        ek=E(included,ik);
        if any(diff(ek)<-o.EnergyTolerance)
            error('read_w90_final_gauge:UnsortedBands','W90 requires ascending included energies.');
        end
        active=find(ek>=lo & ek<=hi);
        if numel(active)<J, error('read_w90_final_gauge:WindowRank','Outer window has fewer than J states at k=%d.',ik); end
        packed=dis(:,:,id(ik));
        if norm(packed(numel(active)+1:end,:),'fro')>o.OrthonormalityTolerance
            error('read_w90_final_gauge:PackedWindow','Nonzero unused rows: incompatible window or matrix format at k=%d.',ik);
        end
        original=included(active);
        U(original,:,ik)=packed(1:numel(active),:)*R;
    else
        original=included;
        U(original,:,ik)=R;
    end
    window_band_indices{ik}=original;
    orth(ik)=norm(U(:,:,ik)'*U(:,:,ik)-eye(J),'fro');
end
if max([orth;rotorth])>o.OrthonormalityTolerance
    error('read_w90_final_gauge:NotOrthonormal', ...
        'Final gauge/rotation is not orthonormal (%.3g > %.3g); no reorthogonalization or fallback.',max([orth;rotorth]),o.OrthonormalityTolerance);
end
frozen=[]; fmax=number(win,'dis_froz_max',[]);
if ~isempty(fmax), frozen=[number(win,'dis_froz_min',lo) fmax]; end
info=struct('M',M,'J',J,'nk',nk,'num_included_bands',nb, ...
    'included_band_indices',included,'excluded_band_indices',excluded, ...
    'window_band_indices',{window_band_indices},'outer_window_eV',[lo hi], ...
    'frozen_window_eV',frozen,'dis_num_iter',number(win,'dis_num_iter',200), ...
    'disentangled',has_dis,'spinors',logical_value(win,'spinors',false), ...
    'kpoints',k,'kgrid_dims',dims,'grid_indices',indices,'grid_shift',shift, ...
    'seed_kpoint_permutation',order,'u_kpoint_permutation',iu, ...
    'orthonormality_error',orth,'rotation_orthonormality_error',rotorth, ...
    'max_eigenvalue_mismatch_eV',max(abs(delta(:))), ...
    'tolerances',o,'source','final U_dis (unpacked) * U, W90 3.x text format');
end

function [A,k,h]=read_u(filename)
fid=fopen(filename,'r');
if fid<0, error('read_w90_final_gauge:MissingGauge', ...
        'Missing final gauge %s. Run Wannier90 with write_u_matrices=true.',filename); end
c=onCleanup(@() fclose(fid)); fgetl(fid); h=sscanf(fgetl(fid),'%d').';
if numel(h)~=3 || any(h<1 | h~=round(h)), error('read_w90_final_gauge:UHeader','Invalid %s.',filename); end
% Header: nk, ncolumns, nrows. Body: Fortran column-major complex pairs.
A=complex(zeros(h(3),h(2),h(1))); k=zeros(h(1),3);
for ik=1:h(1)
    line='';
    while ischar(line) && isempty(strtrim(line)), line=fgetl(fid); end
    if ~ischar(line), error('read_w90_final_gauge:Truncated','Truncated %s.',filename); end
    kv=sscanf(line,'%f');
    if numel(kv)~=3, error('read_w90_final_gauge:UCoordinates','Bad coordinates in %s.',filename); end
    k(ik,:)=kv;
    v=fscanf(fid,'%f',[2 h(2)*h(3)]);
    if numel(v)~=2*h(2)*h(3) || any(~isfinite(v(:)))
        error('read_w90_final_gauge:UBody','Bad matrix body in %s.',filename);
    end
    A(:,:,ik)=reshape(complex(v(1,:),v(2,:)),h(3),h(2));
end
if ~isempty(strtrim(fread(fid,'*char').')) || any(~isfinite(k(:)))
    error('read_w90_final_gauge:TrailingData','Unexpected data in %s.',filename);
end
end

function order=match_kpoints(target,source,tol)
if ~isequal(size(target),size(source)), error('read_w90_final_gauge:KpointCount','Different kpoint counts.'); end
order=zeros(size(target,1),1);
for i=1:size(target,1)
    d=source-target(i,:); d=d-round(d);
    hit=find(max(abs(d),[],2)<tol);
    if numel(hit)~=1, error('read_w90_final_gauge:KpointMatch','Missing/ambiguous kpoint %d.',i); end
    order(i)=hit;
end
if numel(unique(order))~=numel(order), error('read_w90_final_gauge:KpointDuplicate','Duplicate kpoints.'); end
end

function x=number(s,key,fallback)
t=regexp(s,['(?mi)^\s*' key '\s*[=:]\s*([^\s]+)'],'tokens');
if isempty(t), x=fallback; return; end
if numel(t)~=1, error('read_w90_final_gauge:DuplicateKeyword','Duplicate %s.',key); end
x=str2double(regexprep(t{1}{1},'[dD]','e'));
if ~isfinite(x), error('read_w90_final_gauge:Keyword','Invalid %s.',key); end
end

function x=logical_value(s,key,fallback)
t=regexp(s,['(?mi)^\s*' key '\s*[=:]\s*(\.?\w+\.?)'],'tokens');
x=fallback;
if ~isempty(t)
    if numel(t)~=1, error('read_w90_final_gauge:DuplicateKeyword','Duplicate %s.',key); end
    value=lower(t{1}{1});
    if ~ismember(value,{'true','.true.','t','false','.false.','f'})
        error('read_w90_final_gauge:Keyword','Invalid logical %s.',key);
    end
    x=ismember(value,{'true','.true.','t'});
end
end

function k=block_kpoints(s)
t=regexp(s,'(?is)begin\s+kpoints\s*\r?\n(.*?)end\s+kpoints','tokens');
if numel(t)~=1, error('read_w90_final_gauge:KpointBlock','One fractional kpoints block required.'); end
lines=regexp(strtrim(t{1}{1}),'\r?\n','split'); k=zeros(numel(lines),3);
for i=1:numel(lines)
    v=sscanf(lines{i},'%f');
    if numel(v)~=3, error('read_w90_final_gauge:KpointBlock','Malformed fractional kpoints.'); end
    k(i,:)=v;
end
end

function excluded=parse_excluded(s)
t=regexp(s,'(?mi)^\s*exclude_bands\s*[=:]\s*([^\r\n]+)','tokens');
excluded=[]; if isempty(t), return; end
if numel(t)~=1, error('read_w90_final_gauge:ExcludedBands','Duplicate exclude_bands.'); end
items=regexp(strtrim(t{1}{1}),'[,;\s]+','split');
for i=1:numel(items)
    v=regexp(items{i},'^(\d+)(?:[-:](\d+))?$','tokens','once');
    if isempty(v), error('read_w90_final_gauge:ExcludedBands','Unsupported exclude_bands syntax.'); end
    first=str2double(v{1}); last=first;
    if numel(v)>1 && ~isempty(v{2}), last=str2double(v{2}); end
    if last<first, error('read_w90_final_gauge:ExcludedBands','Descending band range.'); end
    excluded=[excluded first:last]; %#ok<AGROW>
end
end
