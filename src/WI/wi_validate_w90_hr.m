function check=wi_validate_w90_hr(hr,physical_HR,E,g,coarse_error,base_tolerance)
%WI_VALIDATE_W90_HR Audit W90 3.x text HR against the final-gauge FFT.
% W90 3.1 writes HR components as F12.6, U/U_dis as F15.10. Check
% EVERY unweighted real-space component, not only sorted eigenvalues.
% No Hamiltonian, gauge, interpolated energy, or error metric is changed.
% Source: v3.1.0 src/hamiltonian.F90 (hamiltonian_write_hr),
% src/plot.F90 (plot_u_matrices), wannier-developers/wannier90.
J=g.J; dims=g.kgrid_dims; nk=prod(dims);
if hr.num_wann~=J || size(E,2)~=nk || numel(physical_HR)~=nk*J*J
    error('wi_validate_w90_hr:Dimensions','Gauge, FFT and HR dimensions disagree.');
end
R=hr.R_vectors; d=hr.degen(:);
if any(~isfinite(physical_HR(:))) || any(~isfinite(hr.H_R(:))) || ...
        numel(hr.H_R)~=size(R,1)*J*J || isempty(R) || ...
        ~isscalar(coarse_error) || ~isfinite(coarse_error) || coarse_error<0
    error('wi_validate_w90_hr:Nonfinite','Invalid/nonfinite Hamiltonian or coarse error.');
end
if any(~isfinite(R(:))) || any(R(:)~=round(R(:))) || ...
        numel(d)~=size(R,1) || any(~isfinite(d) | d<1 | d~=round(d))
    error('wi_validate_w90_hr:Structure','Invalid HR lattice vectors/degeneracies.');
end
indices=mod(R,dims)+1;
linear=sub2ind(dims,indices(:,1),indices(:,2),indices(:,3));
alias_weights=accumarray(linear,1./d,[nk 1]);
alias_error=max(abs(alias_weights-1));
if alias_error>1e-10
    error('wi_validate_w90_hr:AliasWeights', ...
        'HR degeneracies do not form a complete coarse-grid Fourier sum (max weight error %.8g).',alias_error);
end
% A different representative R of the same FFT class acquires a shift phase.
centered=indices-1;
for axis=1:3
    hit=centered(:,axis)>=dims(axis)/2;
    centered(hit,axis)=centered(hit,axis)-dims(axis);
end
phase=exp(-2i*pi*((R-centered)*g.grid_shift(:)));
flat=reshape(physical_HR,nk,J,J);

% Bound the projection change due to BOTH F15.10 gauge factors. True
% U_dis is semi-unitary and true U is unitary. Frobenius bounds also bound
% their operator norms; no reorthogonalization is used.
u_half_step=5e-11; hr_half_step=5e-7;
gauge_bounds=zeros(nk,1);
for ik=1:nk
    tau_R=sqrt(2*J*J)*u_half_step;
    tau=tau_R;
    if g.disentangled
        active=numel(g.window_band_indices{ik});
        tau_D=sqrt(2*active*J)*u_half_step;
        tau=tau_D+tau_R+tau_D*tau_R;
    end
    norm_loaded=sqrt(1+g.orthonormality_error(ik));
    gauge_bounds(ik)=max(abs(E(:,ik)))*(2*norm_loaded*tau+tau*tau);
end
gauge_bound=mean(gauge_bounds);
energy_bound=g.max_eigenvalue_mismatch_eV*max(1+g.orthonormality_error);
scale=max(1,max(abs(E(:))));
fp_budget=64*max([size(E,1) J nk])*eps(scale);
component_tolerance=hr_half_step+gauge_bound+energy_bound+fp_budget;
max_component=0; worst_R=R(1,:); worst_row=1; worst_column=1;
for ir=1:size(R,1)
    expected=reshape(flat(linear(ir),:,:),J,J)*phase(ir);
    stored=hr.H_R(:,:,ir)*d(ir); % undo the legacy reader's 1/ndegen
    delta=stored-expected;
    components=max(abs(real(delta)),abs(imag(delta)));
    [value,index]=max(components(:));
    if value>max_component
        max_component=value; worst_R=R(ir,:);
        [worst_row,worst_column]=ind2sub([J J],index);
    end
end
% Weyl + ||Delta H||_2 <= ||Delta H||_F, including degeneracy weights.
% The coefficient check above prevents this conservative accumulated bound
% from concealing wrong gauges, phases or matching-only eigenvalue spectra.
serialization_band_bound=J*sqrt(2)*hr_half_step*sum(1./d);
coarse_tolerance=base_tolerance+serialization_band_bound+ ...
    max(gauge_bounds)+energy_bound+fp_budget;
check=struct('policy','W90-3.x-text-component-and-coarse-spectrum', ...
    'accepted',max_component<=component_tolerance && coarse_error<=coarse_tolerance, ...
    'hr_component_half_step_eV',hr_half_step,'u_component_half_step',u_half_step, ...
    'precision_source','W90 v3.1.0: hamiltonian_write_hr F12.6; plot_u_matrices F15.10', ...
    'max_raw_component_error_eV',max_component,'raw_component_tolerance_eV',component_tolerance, ...
    'worst_R',worst_R,'worst_row',worst_row,'worst_column',worst_column, ...
    'gauge_projection_bound_eV',gauge_bound,'input_energy_bound_eV',energy_bound, ...
    'floating_point_budget_eV',fp_budget,'alias_weight_error',alias_error, ...
    'coarse_band_error_eV',coarse_error,'base_coarse_tolerance_eV',base_tolerance, ...
    'hr_serialization_band_bound_eV',serialization_band_bound, ...
    'effective_coarse_tolerance_eV',coarse_tolerance, ...
    'is_DFT_accuracy_certificate',false);
end
