function [bands,H_R,info] = wi_gauge_bands(U,E,grid,kpath,efermi,params)
%WI_GAUGE_BANDS Project ORIGINAL diagonal energies, then use shared FFT.
% params=[] disables f, with precisely the same final gauge and engine.
validateattributes(E,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(kpath,{'numeric'},{'2d','real','finite','ncols',3});
validateattributes(efermi,{'numeric'},{'scalar','real','finite'});
[M,nk]=size(E); J=size(U,2);
if size(U,1)~=M || size(U,3)~=nk || any(~isfinite(U(:))) || prod(grid.kgrid_dims)~=nk
    error('wi_gauge_bands:Dimensions','Gauge, eigenvalues and mesh disagree.');
end
info=struct('h_r_is_transformed',~isempty(params));
energies=E;
if ~isempty(params)
    energies=wi_scdm_f_transform(E,params);
    info=params; info.h_r_is_transformed=true;
end
H=zeros([grid.kgrid_dims J J]);
orth=zeros(nk,1); herm=orth;
for ik=1:nk
    A=U(:,:,ik); orth(ik)=norm(A'*A-eye(J),'fro');
    if orth(ik)>5e-7
        error('wi_gauge_bands:NotOrthonormal','Gauge at k=%d is not orthonormal.',ik);
    end
    hk=A'*diag(energies(:,ik))*A;
    herm(ik)=norm(hk-hk','fro'); hk=(hk+hk')/2;
    [i,j,l]=ind2sub(grid.kgrid_dims,grid.grid_indices(ik));
    H(i,j,l,:,:)=hk;
end
[bands,H_R,invdiag]=wi_fourier_interpolate(H,grid.kgrid_dims, ...
    grid.grid_shift,kpath,efermi,info);
if ~isempty(invdiag) && any(~[invdiag.accepted])
    failed=find(~[invdiag.accepted]);
    v=invdiag(failed(1)).verification;
    error('wi_gauge_bands:InverseNotConverged', ...
        ['Inverse failed the per-eigenvalue roundoff-aware test at %d query points. ', ...
        'First failing q=%d, eigenvalue=%d: residual=%.17g eV, tolerance=%.17g eV, ratio=%.6g.'], ...
        numel(failed),failed(1),v.worst_eigenvalue_index,v.worst_residual_eV,v.worst_tolerance_eV,v.worst_residual_over_tolerance);
end
if any(~isfinite(bands(:)))
    error('wi_gauge_bands:NonfiniteBands','Nonfinite interpolated energies.');
end
info.inverse_diagnostics=invdiag;
if ~isempty(invdiag)
    checks=[invdiag.verification];
    roundoff_points=nnz(~[invdiag.converged]);
    info.inverse_summary=struct('policy',checks(1).policy, ...
        'strict_tolerance_eV',checks(1).strict_tolerance_eV, ...
        'roundoff_accepted_query_count',roundoff_points, ...
        'failed_query_count',nnz(~[invdiag.accepted]), ...
        'max_residual_eV',max([checks.max_residual_eV]), ...
        'max_residual_over_tolerance',max([checks.worst_residual_over_tolerance]), ...
        'unresolved_near_cutoff_count',sum([checks.unresolved_near_cutoff_count]), ...
        'physical_energy_accuracy_certified',false);
    if roundoff_points>0
        warning('wi_gauge_bands:RoundoffLimitedInverse', ...
            ['%d query points exceeded legacy 1e-14 eV but passed the per-eigenvalue ', ...
            '8-ULP roundoff budget (max residual %.6g eV). ', ...
            'This is a backward-error check, not a physical-energy accuracy certificate near cutoff.'], ...
            roundoff_points,info.inverse_summary.max_residual_eV);
    end
end
info.orthonormality_error=orth;
info.coarse_hermiticity_error=herm;
info.fourier_convention='centered-R-with-mesh-origin-phase-v1';
info.kgrid_dims=grid.kgrid_dims; info.kgrid_shift_fractional=grid.grid_shift;
end
