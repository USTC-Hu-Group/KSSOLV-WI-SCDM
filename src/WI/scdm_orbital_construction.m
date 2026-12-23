function [wannier_orbitals, orbital_info] = scdm_orbital_construction(Amat, pivot_points, BX, crystal, idxnz, varargin)
% SCDM_ORBITAL_CONSTRUCTION - 构建SCDM Wannier轨道
%
% 功能：goujian
%   从SCDM算法输出的投影矩阵和枢轴点构建实空间Wannier轨道
%
% 输入参数：
%   Amat           - 投影矩阵 [nbands × n_wannier × nkpts]
%   pivot_points   - 枢轴点坐标 [n_wannier × 3] (分数坐标)
%   BX             - 包含波函数的结构体：
%                    .wavefuncell - 元胞数组 [nkpts × 1]
%                    .wavefuncell{ik,1}.psi - 第ik个k点的波函数 [npw × nbands]
%   crystal        - 晶体结构信息：
%                    .kpts        - k点坐标 [nkpts × 3] (晶体坐标)
%                    .supercell   - 晶格矢量 [3 × 3] (Å)
%                    .nkxyz       - FFT网格 [nr1, nr2, nr3]
%   varargin       - 可选参数：
%                    'orthogonalize' - 是否进行Löwdin正交化 (默认: true)
%
% 输出参数：
%   wannier_orbitals - Wannier轨道 [nr1 × nr2 × nr3 × n_wannier]
%   orbital_info     - 轨道信息结构体
%
% 作者：SCDM MATLAB Implementation
% 日期：2024

fprintf('\n=== SCDM轨道构建开始 ===\n');

% 解析可选参数
p = inputParser;
addParameter(p, 'orthogonalize', true, @islogical);
parse(p, varargin{:});
orthogonalize = p.Results.orthogonalize;

% 从crystal结构体中提取参数
k_points = crystal.kpts';  % 转换为 [3 × nkpts] 格式
lattice_vectors = crystal.supercell;
fft_grid = crystal.nkxyz;

% 获取基本参数
[nbands, n_wannier, nkpts] = size(Amat);
[npw, ~] = size(BX.wavefuncell{1,1}.psi);
nr1 = crystal.n1; nr2 = crystal.n2; nr3 = crystal.n3;

fprintf('系统参数：\n');
fprintf('  - Wannier函数数量: %d\n', n_wannier);
fprintf('  - 能带数量: %d\n', nbands);
fprintf('  - k点数量: %d\n', nkpts);
fprintf('  - FFT网格: %d × %d × %d\n', nr1, nr2, nr3);

% 初始化输出数组
wannier_orbitals = zeros(nr1, nr2, nr3, n_wannier);

% 构建实空间网格
[r1_grid, r2_grid, r3_grid] = ndgrid(0:nr1-1, 0:nr2-1, 0:nr3-1);
r1_frac = r1_grid / nr1;
r2_frac = r2_grid / nr2;
r3_frac = r3_grid / nr3;

% 将分数坐标转换为笛卡尔坐标
r_cart = zeros(nr1, nr2, nr3, 3);
for i = 1:3
    r_cart(:,:,:,i) = r1_frac * lattice_vectors(1,i) + ...
                      r2_frac * lattice_vectors(2,i) + ...
                      r3_frac * lattice_vectors(3,i);
end

% 构建G矢量（简化版本，假设已知）
% 注意：实际应用中需要从DFT计算中获取准确的G矢量
fprintf('\n构建Wannier轨道...\n');

% 对每个Wannier函数进行构建
for iw = 1:n_wannier
    fprintf('  处理第 %d/%d 个Wannier函数...\n', iw, n_wannier);
    
    % 初始化当前轨道
    current_orbital = zeros(nr1, nr2, nr3);
    
    % 对所有k点求和
    for ik = 1:nkpts
        k_vec = k_points(:, ik);
        
        % 计算k点权重（简化为等权重）
        k_weight = 1.0 / nkpts;
        
        % 构建当前k点的Wannier函数
        psi_wannier_k = zeros(npw, 1);
        
        % 投影：ψ_w(k) = Σ_n A_nw(k) * ψ_nk
        for ibnd = 1:nbands
            psi_wannier_k = psi_wannier_k + Amat(ibnd, iw, ik) * BX.wavefuncell{ik,1}.psi(:, ibnd);
        end
        
        % 1. 创建一个完整的G空间网格 (nr1 x nr2 x nr3) 
        psi_grid_g = zeros (nr1, nr2, nr3); 
        
        % 2. 使用从 'scdm_matlab' 传入的索引 'idxnz' 
        %    将 npw 个系数填充到 G 空间网格的正确位置 
        psi_grid_g(idxnz) = psi_wannier_k; 
        
        % 3. 执行FFT，得到 u_w(k, r) (Bloch函数的周期部分) 
        u_wannier_k_r = ifftn(psi_grid_g); 
        
        % 4. 计算实空间相位因子 e^(i * k * r) 
        %    我们使用已有的分数坐标网格 (r1_frac, r2_frac, r3_frac) 
        %    和分数坐标 k_vec 
        k_dot_r = k_vec(1) * r1_frac + k_vec(2) * r2_frac + k_vec(3 ) * r3_frac; 
        phase_factor = exp(2i * pi  * k_dot_r); 
        
        % 5. 得到完整的 Bloch 函数 psi_w(k, r) = u_w(k, r) * e^(i * k * r) 
        psi_wannier_k_r = u_wannier_k_r .* phase_factor; 
        
        % 6. 将当前k点的贡献累加到轨道上 
        current_orbital = current_orbital + k_weight * psi_wannier_k_r; 
    end
    
    % 存储轨道（取实部，因为Wannier函数应该是实的）
    wannier_orbitals(:,:,:,iw) = real(current_orbital);
end

% Löwdin正交化（可选）
if orthogonalize
    fprintf('\n=== 执行Löwdin正交化 ===\n');
    wannier_orbitals = cholesky_orthogonalize_orbitals(wannier_orbitals, lattice_vectors);
    fprintf('轨道正交化完成\n');
end

% 计算轨道信息
orbital_info = calculate_orbital_properties(wannier_orbitals, pivot_points, ...
                                          lattice_vectors, fft_grid);

fprintf('\n=== SCDM轨道构建完成 ===\n');
fprintf('轨道统计信息：\n');
for iw = 1:n_wannier
    fprintf('  轨道 %d: 中心 = (%.3f, %.3f, %.3f), 扩展 = %.3f Å\n', ...
            iw, orbital_info.centers(iw,:), orbital_info.spreads(iw));
end

end

%% 辅助函数
function orbital_info = calculate_orbital_properties(wannier_orbitals, pivot_points, ...
                                                   lattice_vectors, fft_grid)
% 计算轨道性质
[nr1, nr2, nr3, n_wannier] = size(wannier_orbitals);
% 初始化输出结构
orbital_info.centers = zeros(n_wannier, 3);
orbital_info.spreads = zeros(n_wannier, 1);
orbital_info.norms = zeros(n_wannier, 1);
orbital_info.pivot_points = pivot_points;
% 构建实空间网格
[r1_grid, r2_grid, r3_grid] = ndgrid(0:nr1-1, 0:nr2-1, 0:nr3-1);
r1_frac = r1_grid / nr1;
r2_frac = r2_grid / nr2;
r3_frac = r3_grid / nr3;
% 计算体积元
dV = abs(det(lattice_vectors)) / (nr1 * nr2 * nr3);
for iw = 1:n_wannier
    orbital = wannier_orbitals(:,:,:,iw);
    
    % 计算归一化范数 (norm)
    norm_sq = sum(orbital(:).^2) * dV;
    orbital_info.norms(iw) = sqrt(norm_sq);
    
    % 归一化轨道
    if norm_sq > 1e-10
        orbital = orbital / sqrt(norm_sq);
    end
    
    % 计算电荷中心 (fractions)
    total_charge = sum(orbital(:).^2) * dV;
    if total_charge > 1e-10
        center_frac = zeros(1, 3);
        
        center_frac(1) = sum(sum(sum(orbital.^2 .* r1_frac))) * dV / total_charge;
        center_frac(2) = sum(sum(sum(orbital.^2 .* r2_frac))) * dV / total_charge;
        center_frac(3) = sum(sum(sum(orbital.^2 .* r3_frac))) * dV / total_charge;
        
        % 转换为笛卡尔坐标
        orbital_info.centers(iw, :) = center_frac * lattice_vectors;
    end
    
    % 计算扩展（二阶矩）
    if total_charge > 1e-10
        spread_sq = 0;
        center_cart = orbital_info.centers(iw, :);
        
        % 构建笛卡尔坐标网格
        r_cart = zeros(nr1, nr2, nr3, 3);
        for i = 1:3
            r_cart(:,:,:,i) = r1_frac * lattice_vectors(1,i) + ...
                              r2_frac * lattice_vectors(2,i) + ...
                              r3_frac * lattice_vectors(3,i);
        end

        % 计算 r^2 - <r>^2
        % 注意：我们需要处理跨越周期性边界的中心
        % (这是一个简化的计算，没有处理周期性边界)
        % (更严格的Wannier spread计算需要处理跨边界的r)
        
        dr_sq = (r_cart(:,:,:,1) - center_cart(1)).^2 + ...
                (r_cart(:,:,:,2) - center_cart(2)).^2 + ...
                (r_cart(:,:,:,3) - center_cart(3)).^2;
        
        spread_sq = sum(sum(sum(orbital.^2 .* dr_sq))) * dV / total_charge;

        orbital_info.spreads(iw) = sqrt(spread_sq);
    end
end
end

function orthogonal_orbitals = cholesky_orthogonalize_orbitals(wannier_orbitals, lattice_vectors)
% CHOLESKY_ORTHOGONALIZE_ORBITALS - 使用 Löwdin (对称) 分解正交化Wannier轨道
%
% 输入参数：
%   wannier_orbitals - 原始Wannier轨道 [nr1 × nr2 × nr3 × n_wannier]
%   lattice_vectors  - 晶格矢量 [3 × 3] (Å)
%
% 输出参数：
%   orthogonal_orbitals - 正交化后的Wannier轨道 [nr1 × nr2 × nr3 × n_wannier]

[nr1, nr2, nr3, n_wannier] = size(wannier_orbitals);
% 计算体积元
V_cell = abs(det(lattice_vectors));
dV = V_cell / (nr1 * nr2 * nr3);

fprintf('  计算轨道重叠矩阵...\n');
% 计算重叠矩阵 S_ij = <ψ_i|ψ_j>
S = zeros(n_wannier, n_wannier);
for i = 1:n_wannier
    for j = i:n_wannier  % 利用对称性
        overlap = 0;
        for ir1 = 1:nr1
            for ir2 = 1:nr2
                for ir3 = 1:nr3
                    overlap = overlap + wannier_orbitals(ir1,ir2,ir3,i) * ...
                                      wannier_orbitals(ir1,ir2,ir3,j) * dV;
                end
            end
        end
        S(i,j) = overlap;
        if i ~= j
            S(j,i) = overlap;  % 对称性
        end
    end
end

% 检查重叠矩阵的条件数
cond_S = cond(S);
fprintf('  重叠矩阵条件数: %.2e\n', cond_S);
% 输出对角元素（应该接近1）
fprintf('  重叠矩阵对角元素: ');
for i = 1:n_wannier
    fprintf('%.4f ', S(i,i));
end
fprintf('\n');

% -----------------------------------------------------------------
% 始终使用 Löwdin (对称) 正交化
% -----------------------------------------------------------------
fprintf('  应用 Löwdin (对称) 正交化...\n');

% 使用特征值分解 S = V * D * V'
[V, D] = eig(S);
eigenvals = diag(D);

% 检查负特征值
if any(eigenvals < 1e-12)
    fprintf('  警告: 发现小特征值，最小值 = %.2e\n', min(eigenvals));
    eigenvals(eigenvals < 1e-12) = 1e-12;  % 正则化
end

% 构造 S^{-1/2} = V * D^{-1/2} * V'
S_inv_half = V * diag(1./sqrt(eigenvals)) * V';

% 应用变换: ψ_orthogonal = S^{-1/2} * ψ_original
orthogonal_orbitals = zeros(size(wannier_orbitals));
for ir1 = 1:nr1
    for ir2 = 1:nr2
        for ir3 = 1:nr3
            % 将 (ir1,ir2,ir3) 处的 n_wannier 个值作为一个向量
            orbital_vec = squeeze(wannier_orbitals(ir1,ir2,ir3,:));
            % 应用 S^{-1/2} 矩阵变换
            orthogonal_vec = S_inv_half * orbital_vec;
            % 存储回网格
            orthogonal_orbitals(ir1,ir2,ir3,:) = orthogonal_vec;
        end
    end
end

% -----------------------------------------------------------------
% (已删除原先的 Cholesky L_inv 变换)
% -----------------------------------------------------------------

% 验证正交性
fprintf('  验证正交性...\n');
S_new = zeros(n_wannier, n_wannier);
for i = 1:n_wannier
    for j = i:n_wannier
        overlap = 0;
        for ir1 = 1:nr1
            for ir2 = 1:nr2
                for ir3 = 1:nr3
                    overlap = overlap + orthogonal_orbitals(ir1,ir2,ir3,i) * ...
                                      orthogonal_orbitals(ir1,ir2,ir3,j) * dV;
                end
            end
        end
        S_new(i,j) = overlap;
        if i ~= j
            S_new(j,i) = overlap;
        end
    end
end
% 检查正交性
max_offdiag_new = max(abs(S_new - eye(n_wannier)), [], 'all'); % 使用 'all' 确保找到全局最大值
fprintf('  正交化后最大偏差: %.2e\n', max_offdiag_new);
end