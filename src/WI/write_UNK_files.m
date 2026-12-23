function write_UNK_files(BX, crystal, write_unk)
%WRITE_UNK_FILES 保存实空间周期波函数，支持标量和 SOC。
% 默认写 tmp/UNK_cache/wavefunctions.bin。设置环境变量 WI_WRITE_UNK=1
% 或传入第三个参数 true 时，按原格式写 tmp/UNKxxxxx.1 或 .NC。
% 第三个参数优先。后续步骤按文件自动识别，无需再次设置开关。

if nargin < 3
    switch strtrim(getenv('WI_WRITE_UNK'))
        case {'', '0'}
            write_unk = false;
        case '1'
            write_unk = true;
        otherwise
            error('write_UNK_files:InvalidSwitch', 'WI_WRITE_UNK 必须是 0 或 1。');
    end
else
    validateattributes(write_unk, {'logical','numeric'}, {'scalar','binary'}, ...
        mfilename, 'write_unk');
end

unk_dir = fullfile(pwd, 'tmp');
if ~exist(unk_dir, 'dir')
    mkdir(unk_dir);
end

% 两种模式互斥，避免后续任务读到上一轮的数据。
% 旧版批处理用 dir('tmp/UNK*') 检查导出阶段。独立目录同时让
% Wannier90 的绘图文件筛选跳过二进制数据。
cache_dir = fullfile(unk_dir, 'UNK_cache');
cache_file = fullfile(cache_dir, 'wavefunctions.bin');
if write_unk && isfile(cache_file)
    delete(cache_file);
    if isfile(cache_file)
        error('write_UNK_files:StaleCache', '无法清理旧缓存: %s', cache_file);
    end
    % 只移除空目录，以便旧脚本按 UNK* 统计文本文件数。
    entries = dir(cache_dir);
    if all(ismember({entries.name}, {'.','..'}))
        rmdir(cache_dir);
    end
end
if ~isempty(dir('UNK*.1'))
    delete('UNK*.1');
    fprintf('已清理当前文件夹内的旧 UNK*.1 文件。\n');
end
if ~isempty(dir('UNK*.NC'))
    delete('UNK*.NC');
    fprintf('已清理当前文件夹内的旧 UNK*.NC 文件。\n');
end
if ~isempty(dir(fullfile(unk_dir, 'UNK*.1')))
    delete(fullfile(unk_dir, 'UNK*.1'));
    fprintf('已清理 tmp 文件夹内的旧 UNK*.1 文件。\n');
end
if ~isempty(dir(fullfile(unk_dir, 'UNK*.NC')))
    delete(fullfile(unk_dir, 'UNK*.NC'));
    fprintf('已清理 tmp 文件夹内的旧 UNK*.NC 文件。\n');
end

% 提取基本信息
if isprop(BX, 'wavefuncell') && ~isempty(BX.wavefuncell)
    nkpts = length(BX.wavefuncell);
elseif isprop(BX, 'psi')
    nkpts = 1;
else
    nkpts = 0;
end

if nkpts == 0, error('没有找到波函数数据'); end

% 检查 Spin 设置
nspin = 1;
if isprop(crystal, 'nspin')
    nspin = crystal.nspin;
end

is_soc = (nspin == 4);

if ~write_unk
    fprintf('使用双精度波函数缓存 (nspin=%d): %s\n', nspin, cache_file);
elseif is_soc
    fprintf('检测到 SOC 模式 (nspin=4)。将生成 UNKxxxxx.NC 文件。\n');
else
    fprintf('检测到标准模式 (nspin=%d)。将生成 UNKxxxxx.1 文件。\n', nspin);
end

% 获取能带数量 (nbands)
if nkpts == 1 && isprop(BX, 'psi')
    nbands = size(BX.psi, 2);
else
    nbands = size(BX.wavefuncell{1,1}.psi, 2);
end

nx = crystal.n1;
ny = crystal.n2;
nz = crystal.n3;

fprintf('网格尺寸: %d x %d x %d\n', nx, ny, nz);
fprintf('K点数量: %d\n', nkpts);
fprintf('能带数量: %d\n', nbands);
fprintf('输出目录: %s\n', unk_dir);

if ~write_unk
    % WI01: little-endian, seven uint32 fields followed by fixed-size
    % k-point blocks. The double values have the same order as UNK text.
    if ~isfolder(cache_dir), mkdir(cache_dir); end
    fid = fopen(cache_file, 'w', 'ieee-le');
    if fid == -1, error('无法创建文件: %s', cache_file); end
    cleanup = onCleanup(@() fclose(fid));
    header = [hex2dec('57493031'), nx, ny, nz, nkpts, nbands, 1 + is_soc];
    if fwrite(fid, header, 'uint32') ~= numel(header)
        error('write_UNK_files:WriteFailed', '无法写入缓存头: %s', cache_file);
    end
end

% === 循环处理每个 K 点 ===
for ik = 1:nkpts
    t_start = tic;
    
    % 获取数据
    if nkpts == 1 && isprop(BX, 'psi')
        % 单 K 点 / Gamma 点模式
        psi_k = BX.psi;
        if isprop(BX, 'idxnz')
            idxnz = BX.idxnz;
        else
            error('单 K 点模式下，BX 结构体必须包含 .idxnz 字段');
        end
    else
        % 多 K 点 / wavefuncell 模式
        wave_data = BX.wavefuncell{ik, 1};
        psi_k = wave_data.psi;      % [rows, nbands]
        idxnz = wave_data.idxnz;    % [n_plane_waves, 1]
    end
    
    npw = length(idxnz);
    
    % 维度检查
    if is_soc
        if size(psi_k, 1) ~= 2 * npw
            error('k点%d (SOC模式): psi行数 (%d) 应为 idxnz长度 (%d) 的2倍', ...
                ik, size(psi_k, 1), npw);
        end
    else
        if size(psi_k, 1) ~= npw
            error('k点%d (标准模式): psi行数 (%d) 与 idxnz长度 (%d) 不一致', ...
                ik, size(psi_k, 1), npw);
        end
    end
    
    if write_unk
        if is_soc
            filename = sprintf('UNK%05d.NC', ik);
        else
            filename = sprintf('UNK%05d.1', ik);
        end
        filepath = fullfile(unk_dir, filename);
        fid = fopen(filepath, 'w');
        if fid == -1, error('无法创建文件: %s', filepath); end
        cleanup = onCleanup(@() fclose(fid));
        fprintf(fid, '%5d %5d %5d %5d %5d\n', nx, ny, nz, ik, nbands);
    else
        filepath = sprintf('k = %d/%d', ik, nkpts);
    end
    
    % 2. 处理所有能带
    for iband = 1:nbands
         if is_soc
            % === SOC 模式处理 (双分量) ===
        
            % --- A. 分离 Spin Up / Spin Down 分量 ---
            % 前 npw 行是 Up，后 npw 行是 Down
            psi_k_up = psi_k(1:npw, iband);
            psi_k_dw = psi_k(npw+1:2*npw, iband);
        
            % --- B. 构建倒空间网格 ---
            grid_rec_up = zeros(nx, ny, nz);
            grid_rec_dw = zeros(nx, ny, nz);
        
            grid_rec_up(idxnz) = psi_k_up;
            grid_rec_dw(idxnz) = psi_k_dw;
        
            % --- C. FFT 到实空间 ---
            psi_real_up = ifftn(grid_rec_up);
            psi_real_dw = ifftn(grid_rec_dw);
        
            % --- D. 强制实空间归一化 (针对整个 Spinor) ---
            % 先拉直为列向量，方便后续处理
            u_col = psi_real_up(:);
            d_col = psi_real_dw(:);
            
            % 计算总模长: sqrt( sum(|up|^2) + sum(|dw|^2) )
            total_norm = norm([u_col; d_col]);
        
            if total_norm > 1e-12
                u_col = u_col / total_norm;
                d_col = d_col / total_norm;
            end
        
            % --- E. 交替排列与写入 (关键修改) ---
            
            % 1. 交替混合 Up 和 Down
            % 构造矩阵 [u1, u2, ...; d1, d2, ...]
            % 展平后变成列向量: [u1, d1, u2, d2, ...]
            combined_matrix = [u_col.'; d_col.']; 
            psi_interleaved = combined_matrix(:); 
            
            % 2. 构建输出矩阵
            % 目标格式: 每一行写一个复数 (实部 虚部)
            % fprintf 是按列读取的，所以我们要构造一个 2行的矩阵：
            % Row 1: 实部
            % Row 2: 虚部
            data_to_write = [real(psi_interleaved).'; imag(psi_interleaved).'];
            
        else
            % === 标准模式处理 (单分量) ===
            
            % --- A. 构建倒空间网格 ---
            psi_grid_reciprocal = zeros(nx, ny, nz);
            psi_grid_reciprocal(idxnz) = psi_k(:, iband);
            
            % --- B. FFT 到实空间 ---
            psi_grid_real = ifftn(psi_grid_reciprocal);
            
            % --- C. 强制实空间归一化 ---
            psi_grid_real = psi_grid_real / norm(psi_grid_real(:));
            
            % --- D. 向量化写入 ---
            data_to_write = [real(psi_grid_real(:))'; imag(psi_grid_real(:))'];
        end

        if write_unk
            fprintf(fid, '%16.10E %16.10E\n', data_to_write);
        elseif fwrite(fid, data_to_write, 'double') ~= numel(data_to_write)
            error('write_UNK_files:WriteFailed', ...
                '写入波函数缓存失败 (k=%d, band=%d): %s', ik, iband, cache_file);
        end
    end
    
    if write_unk, clear cleanup; end
    t_end = toc(t_start);
    
    % 减少打印频率
    if mod(ik, 100) == 0 || ik == 1 || ik == nkpts
        fprintf('已完成 %s (耗时 %.2fs)\n', filepath, t_end);
    end
end

clear cleanup
if write_unk
    fprintf('所有 UNK 文件生成完毕。\n');
else
    fprintf('波函数缓存生成完毕，已跳过 UNK 文本输出。\n');
end
end
