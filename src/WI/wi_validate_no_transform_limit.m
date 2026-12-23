function check=wi_validate_no_transform_limit(U,E,g,efermi,stored_nodes,HR)
%WI_VALIDATE_NO_TRANSFORM_LIMIT Test reconstruction at the actual FFT nodes.
% Decimal input coordinates need not equal m./N+shift in floating point.
% Do not change the user path, FFT, Hamiltonians, or the 1e-8 eV node tolerance.
nk=g.nk; J=g.J; dims=g.kgrid_dims;
assert(numel(g.grid_indices)==nk && numel(unique(g.grid_indices))==nk);
assert(numel(HR)==nk*J*J && isequal(size(stored_nodes),[nk J]));
[i,j,k]=ind2sub(dims,g.grid_indices);
exact=([i(:) j(:) k(:)]-1)./dims+g.grid_shift;
delta=mod(g.kpoints-exact+.5,1)-.5;
coordinate_tol=1e-8;
if isfield(g,'tolerances'), coordinate_tol=g.tolerances.KpointTolerance; end
if max(abs(delta),[],'all')>coordinate_tol
    error('wi_validate_no_transform_limit:NonuniformCoordinates', ...
        'Input coordinates differ from the declared FFT nodes beyond the existing k-point matching tolerance.');
end
canonical=wi_gauge_bands(U,E,g,exact,efermi,[]);
direct=zeros(nk,J);
for ik=1:nk
    A=U(:,:,ik);h=A'*diag(E(:,ik))*A;
    direct(ik,:)=sort(real(eig((h+h')/2))).'-efermi*27.211386246;
end
[r1,r2,r3]=ndgrid(0:dims(1)-1,0:dims(2)-1,0:dims(3)-1);
r={r1,r2,r3};
for d=1:3,r{d}(r{d}>=dims(d)/2)=r{d}(r{d}>=dims(d)/2)-dims(d);end
% For each exponential/cosine Nyquist factor, |d phi / d q_d|<=2*pi*|R_d|.
% Triangle inequality + Frobenius norm bounds the operator difference; Weyl
% then bounds every Hermitian band shift due to coordinate serialization.
norms=sqrt(sum(abs(reshape(HR,nk,[])).^2,2));
lipschitz=2*pi*sum(norms.*abs([r{1}(:) r{2}(:) r{3}(:)]),1);
phase_bound=abs(delta)*lipschitz.';
fp_budget=max(1e-12,64*max(nk,J)*eps(max(1,max(abs(E(:))))));
changes=max(abs(stored_nodes-canonical),[],2);
exact_error=max(abs(canonical-direct),[],'all');
check=struct('accepted',exact_error<1e-8 && all(changes<=phase_bound+2*fp_budget), ...
    'exact_grid_reconstruction_eV',exact_error,'exact_grid_tolerance_eV',1e-8, ...
    'stored_coordinate_reconstruction_eV',max(abs(stored_nodes-direct),[],'all'), ...
    'max_coordinate_roundoff',max(abs(delta),[],'all'), ...
    'coordinate_matching_tolerance',coordinate_tol, ...
    'phase_roundoff_Weyl_bound_eV',max(phase_bound), ...
    'rounding_bound_excess_eV',max(changes-phase_bound), ...
    'arithmetic_budget_eV',fp_budget,'Lipschitz_axes_eV',lipschitz, ...
    'policy','exact-FFT-node-identity-plus-coordinate-phase-bound-v1', ...
    'scope','validation only; arbitrary query path and interpolation algorithms unchanged');
end
