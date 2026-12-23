function visualize_orbitals(nx, ny, nz, W_matrix)
% VISUALIZE_ORBITALS 交互式查看实空间轨道
%
% 用法:
%   visualize_orbitals(nx, ny, nz, W_matrix)
%
% 输入:
%   nx, ny, nz : 网格在 x, y, z 方向的点数
%   W_matrix   : 大小为 [nx*ny*nz, N_orbitals] 的矩阵
%                每一列代表一个轨道在实空间的数值
%
% 示例:
%   nx=20; ny=20; nz=20;
%   data = randn(nx*ny*nz, 5); % 模拟数据
%   visualize_orbitals(nx, ny, nz, data);

    %% 1. 数据检查
    [total_points, n_orbs] = size(W_matrix);
    if total_points ~= nx * ny * nz
        error('维度不匹配: W_matrix 的行数 (%d) 不等于 nx*ny*nz (%d)', total_points, nx*ny*nz);
    end

    %% 2. 初始化 GUI 界面
    hFig = figure('Name', 'Orbital Visualizer', 'NumberTitle', 'off', ...
                  'Color', 'w', 'Position', [100, 100, 1000, 700]);
    
    % 创建绘图区
    ax = axes('Parent', hFig, 'Position', [0.05, 0.2, 0.9, 0.75]);
    grid(ax, 'on');
    axis(ax, 'equal');
    xlabel(ax, 'X Grid'); ylabel(ax, 'Y Grid'); zlabel(ax, 'Z Grid');
    view(ax, 3);      % 默认 3D 视角
    light(ax, 'Position', [1 1 1], 'Style', 'infinite'); % 添加光源
    lighting(ax, 'gouraud'); % 光滑光照处理
    hold(ax, 'on');

    % 状态变量
    current_orb_idx = 1;
    current_iso_frac = 0.15; % 默认等值面阈值 (相对于最大值的百分比)
    
    % 预先生成网格坐标 (使用 ndgrid 匹配 MATLAB 的矩阵索引顺序)
    [X, Y, Z] = ndgrid(1:nx, 1:ny, 1:nz);

    %% 3. UI 控件 (滑块和文本)
    
    % --- 轨道选择滑块 ---
    uicontrol('Parent', hFig, 'Style', 'text', 'Position', [50, 80, 100, 20], ...
              'String', 'Select Orbital:', 'FontSize', 10, 'HorizontalAlignment', 'left');
    txt_orb = uicontrol('Parent', hFig, 'Style', 'text', 'Position', [150, 80, 50, 20], ...
              'String', num2str(current_orb_idx), 'FontSize', 10, 'FontWeight', 'bold');
    sld_orb = uicontrol('Parent', hFig, 'Style', 'slider', 'Position', [50, 50, 300, 20], ...
              'Min', 1, 'Max', n_orbs, 'Value', 1, 'SliderStep', [1/(n_orbs-1), 10/(n_orbs-1)], ...
              'Callback', @update_orbital_idx);
    if n_orbs == 1, set(sld_orb, 'Enable', 'off'); end % 只有一个轨道时禁用
          
    % --- 等值面阈值滑块 ---
    uicontrol('Parent', hFig, 'Style', 'text', 'Position', [450, 80, 120, 20], ...
              'String', 'Isovalue Threshold:', 'FontSize', 10, 'HorizontalAlignment', 'left');
    txt_iso = uicontrol('Parent', hFig, 'Style', 'text', 'Position', [580, 80, 50, 20], ...
              'String', num2str(current_iso_frac), 'FontSize', 10, 'FontWeight', 'bold');
    sld_iso = uicontrol('Parent', hFig, 'Style', 'slider', 'Position', [450, 50, 300, 20], ...
              'Min', 0.01, 'Max', 0.99, 'Value', current_iso_frac, ...
              'Callback', @update_iso_val);

    % 保存当前的 patch 对象句柄，用于更新时删除旧图
    hPatchPos = [];
    hPatchNeg = [];

    % 首次绘图
    redraw();

    %% 4. 回调函数与绘图逻辑
    
    function update_orbital_idx(src, ~)
        val = round(get(src, 'Value')); % 确保索引是整数
        if val ~= current_orb_idx
            current_orb_idx = val;
            set(txt_orb, 'String', num2str(current_orb_idx));
            redraw();
        end
    end

    function update_iso_val(src, ~)
        val = get(src, 'Value');
        current_iso_frac = val;
        set(txt_iso, 'String', num2str(val, '%.2f'));
        redraw();
    end

    function redraw()
        % 清理旧的 Patch
        if ~isempty(hPatchPos) && isvalid(hPatchPos), delete(hPatchPos); end
        if ~isempty(hPatchNeg) && isvalid(hPatchNeg), delete(hPatchNeg); end
        
        % 1. 获取当前轨道数据并 Reshape
        % 注意：MATLAB reshape 是列优先，完全符合你之前的 nx 变化最快的逻辑
        vol_data = reshape(W_matrix(:, current_orb_idx), nx, ny, nz);
        
        % 如果数据是复数，取实部 (Wannier 函数通常看实部相位)
        if ~isreal(vol_data)
            vol_data = abs(vol_data);
           title(ax, sprintf('Orbital #%d (Magnitude/Density)', current_orb_idx));
        else
            title(ax, sprintf('Orbital #%d', current_orb_idx));
        end

        % 2. 计算阈值
        max_val = max(abs(vol_data(:)));
        if max_val == 0, return; end % 避免全零矩阵报错
        iso_val = max_val * current_iso_frac;

        % 3. 绘制正值部分 (红色)
        % isonormals 用于让光照看起来更平滑
        fv_pos = isosurface(X, Y, Z, vol_data, iso_val);
        hPatchPos = patch(ax, fv_pos);
        set(hPatchPos, 'FaceColor', 'red', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
        isonormals(X, Y, Z, vol_data, hPatchPos);

        % 4. 绘制负值部分 (蓝色)
        fv_neg = isosurface(X, Y, Z, vol_data, -iso_val);
        hPatchNeg = patch(ax, fv_neg);
        set(hPatchNeg, 'FaceColor', 'blue', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
        isonormals(X, Y, Z, vol_data, hPatchNeg);
        
        % 5. 刷新视图
        drawnow;
    end

end