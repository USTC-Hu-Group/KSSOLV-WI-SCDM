function [interpolated_bands, H_R, inverse_diagnostics, path_matrices] = wi_fourier_interpolate( ...
    H_wann_k, k_grid_dims, grid_shift, k_path_fine, efermi, transform_info)
%WI_FOURIER_INTERPOLATE Shared legacy centered FFT/Nyquist interpolation.
% H_wann_k: [N1 N2 N3 J J], energies eV; efermi Hartree.
% Optional path_matrices retains the interpolated matrices before diagonalization.
% Extraction from compute_scdm_only_bands, preserving operation order.
nk = prod(k_grid_dims);
n_wannier = size(H_wann_k,4);
n_fine = size(k_path_fine,1);
use_wi_scdm_f = isfield(transform_info,'h_r_is_transformed') && ...
    transform_info.h_r_is_transformed;
inverse_diagnostics = struct([]);
%% 3. 傅里叶变换到实空间 H(R)
[R1, R2, R3] = ndgrid(0:k_grid_dims(1)-1, 0:k_grid_dims(2)-1, 0:k_grid_dims(3)-1);
% Center the integer FFT indices (not a metric-based Wigner-Seitz cell).
R1(R1 >= k_grid_dims(1)/2) = R1(R1 >= k_grid_dims(1)/2) - k_grid_dims(1);
R2(R2 >= k_grid_dims(2)/2) = R2(R2 >= k_grid_dims(2)/2) - k_grid_dims(2);
R3(R3 >= k_grid_dims(3)/2) = R3(R3 >= k_grid_dims(3)/2) - k_grid_dims(3);
% For k_m = m./N + delta, FFT returns C_R relative to the mesh origin.
% The physical Fourier coefficients are H_R = exp(-2*pi*i*delta.R) C_R.
origin_phase = exp(-2i*pi*(R1.*grid_shift(1) + ...
    R2.*grid_shift(2) + R3.*grid_shift(3)));
fprintf('  执行 FFT 变换到实空间 H(R)...\n');
H_R = zeros(size(H_wann_k));
H_fft_flat = zeros(nk, n_wannier, n_wannier);
for i = 1:n_wannier
    for j = 1:n_wannier
        coefficients = fftn(H_wann_k(:, :, :, i, j)) / nk;
        H_R(:, :, :, i, j) = coefficients .* origin_phase;
        H_fft_flat(:, i, j) = coefficients(:);
    end
end
%% 4. 傅里叶插值回 k' 空间
interpolated_bands = zeros(n_fine, n_wannier);
if nargout >= 4
    path_matrices = complex(zeros(n_wannier, n_wannier, n_fine));
end
fprintf('  正在插值到 %d 个精细 k 点...\n', n_fine);
for ik = 1:n_fine
    % C_R is evaluated at q = k' - delta, including all Nyquist terms.
    k_prime = k_path_fine(ik, :) - grid_shift;
    
    % 计算相位
    % H(k') = sum_R C(R) * exp(2*pi*i*(k'-delta).R).
    % 对居中的整数 FFT 网格进行边界对称化：
    % 对于偶数网格 N，边界点 -N/2 实际上对应 aliased 的 +N/2。
    % 为保证插值平滑性和 Hermiticity，需将边界项权重设为 0.5，并在 +N/2 处添加镜像项。
    % 简而言之，对于边界维度 d，将 e^(i k_d R_d) 替换为 cos(k_d * N_d * pi)。
    
    % 初始化相位因子
    % phase_factor = exp(2i * pi * (R1*k1 + R2*k2 + R3*k3))
    phase_exponent = R1(:)*k_prime(1) + R2(:)*k_prime(2) + R3(:)*k_prime(3);
    phase_factor = exp(2i * pi * phase_exponent);
    
    % 应用 FFT 网格边界修正 (Symmetrization)
    % 针对每个维度检查偶数网格的边界点
    
    % Dimension 1
    if mod(k_grid_dims(1), 2) == 0
        boundary_idx_1 = (R1(:) == -k_grid_dims(1)/2);
        % 将 e^(-i pi k N) 替换为 cos(pi k N)
        % 原相位因子中该维度的贡献是 exp(2pi * i * k * (-N/2)) = exp(-i * pi * k * N)
        % 我们将其修正为 0.5 * (exp(...) + exp(+...)) = cos(pi * k * N)
        % 实现方式：乘以 cos/exp
        
        correction_factor = cos(pi * k_prime(1) * k_grid_dims(1)) ./ ...
                            exp(2i * pi * k_prime(1) * (-k_grid_dims(1)/2));
        
        % 避免除零（理论上 exp 不会为0，但为了数值安全）
        phase_factor(boundary_idx_1) = phase_factor(boundary_idx_1) .* correction_factor;
    end
    
    % Dimension 2
    if mod(k_grid_dims(2), 2) == 0
        boundary_idx_2 = (R2(:) == -k_grid_dims(2)/2);
        correction_factor = cos(pi * k_prime(2) * k_grid_dims(2)) ./ ...
                            exp(2i * pi * k_prime(2) * (-k_grid_dims(2)/2));
        phase_factor(boundary_idx_2) = phase_factor(boundary_idx_2) .* correction_factor;
    end
    
    % Dimension 3
    if mod(k_grid_dims(3), 2) == 0
        boundary_idx_3 = (R3(:) == -k_grid_dims(3)/2);
        correction_factor = cos(pi * k_prime(3) * k_grid_dims(3)) ./ ...
                            exp(2i * pi * k_prime(3) * (-k_grid_dims(3)/2));
        phase_factor(boundary_idx_3) = phase_factor(boundary_idx_3) .* correction_factor;
    end
    
    exp_phase = phase_factor;
    
    % 求和: H(k') = sum_R H(R) * e^(ikR)
    H_k_prime = zeros(n_wannier, n_wannier);
    for m = 1:n_wannier
        for n = 1:n_wannier
            H_k_prime(m, n) = sum(H_fft_flat(:, m, n) .* exp_phase);
        end
    end
    
    if nargout >= 4
        path_matrices(:, :, ik) = H_k_prime;
    end
    % 对角化。WI-SCDM-f 先得到 f(E)，再通过 f^{-1} 回到真实能量。
    if use_wi_scdm_f
        H_k_prime = (H_k_prime + H_k_prime') / 2;
        transformed_evals = eig(H_k_prime);
        [evals, invdiag] = wi_scdm_f_inverse(transformed_evals, transform_info);
        invdiag.verification = wi_verify_inverse_result(transformed_evals,evals,transform_info,invdiag);
        invdiag.accepted = invdiag.verification.accepted;
        if ik==1
            inverse_diagnostics = invdiag;
        else
            inverse_diagnostics(ik) = invdiag;
        end
    else
        evals = eig(H_k_prime);
    end
    interpolated_bands(ik, :) = sort(real(evals));
end

    efermi_eV =   efermi*27.211386246;
    interpolated_bands = interpolated_bands - efermi_eV;
    fprintf('  已平移能带，E_fermi = %.4f eV\n', efermi_eV);
fprintf('=== SCDM 插值计算完成 ===\n');
end
