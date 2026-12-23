function visualize_wannier(W, varargin)
% VISUALIZE_WANNIER 可视化复数Wannier轨道 (4D Tensor)
% 
% 用法:
%   visualize_wannier(W)
%   visualize_wannier(W, 'isovalue', 0.1)
%
% 输入:
%   W - 4D 复数张量 [nr1, nr2, nr3, n_wannier]
%       nr1, nr2, nr3: 实空间网格点数 (对应 X, Y, Z)
%       n_wannier: 轨道索引
%
% 可选参数 (Name-Value):
%   'isovalue' - 等值面阈值 (默认: 自动计算为最大振幅的 20%)
%
% 功能:
%   1. 提取指定轨道的 3D 数据 Vol = W(:,:,:,n)
%   2. 计算振幅 Mag = abs(Vol) 并生成等值面
%   3. 计算相位 Phase = angle(Vol) 并映射到等值面颜色
%   4. 提供交互式界面调整轨道索引和等值面阈值

    % === 输入解析 ===
    p = inputParser;
    addRequired(p, 'W', @(x) isnumeric(x) && ndims(x) >= 3); % 允许 3D (单个轨道) 或 4D
    addParameter(p, 'isovalue', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
    parse(p, W, varargin{:});
    
    W = p.Results.W;
    init_iso = p.Results.isovalue;
    
    % 处理维度
    if ndims(W) == 3
        % 如果输入是 3D，假定只有一个轨道
        [nr1, nr2, nr3] = size(W);
        n_wannier = 1;
        % 重塑为 4D 以便统一处理
        W = reshape(W, [nr1, nr2, nr3, 1]);
    else
        [nr1, nr2, nr3, n_wannier] = size(W);
    end

    % 检查维度是否过小 (单原子层或一维链)
    if min([nr1, nr2, nr3]) < 2
        error('visualize_wannier:DimensionTooSmall', ...
              '所有空间维度必须至少包含 2 个点 (当前: %d x %d x %d)。\n对于低维系统，请使用 surf 或 imagesc 可视化切片。', nr1, nr2, nr3);
    end
    
    % === 坐标系转换 (ndgrid -> meshgrid) ===
    % 输入 W 是 ndgrid 格式: Dim 1 = X (nr1), Dim 2 = Y (nr2), Dim 3 = Z (nr3)
    % MATLAB 可视化函数 (isosurface, interp3) 通常偏好 meshgrid 格式:
    % Dim 1 = Y (rows), Dim 2 = X (cols), Dim 3 = Z
    % 为了兼容性并解决 isocolors 可能的 bug，我们将数据转换为 meshgrid 格式
    
    % Permute: [2 1 3 4] 交换前两个维度
    % 新 W 的大小: [nr2, nr1, nr3, n_wannier]
    W = permute(W, [2 1 3 4]);
    
    % 构建 meshgrid
    % 这里的 x 范围是 1:nr1 (对应原始 Dim 1), y 范围是 1:nr2 (对应原始 Dim 2)
    % 生成的网格大小为 [nr2, nr1, nr3] (符合 permute 后的 W)
    [X, Y, Z] = meshgrid(1:nr1, 1:nr2, 1:nr3);
    
    % 默认等值面阈值策略
    if isempty(init_iso)
        % 取第一个轨道最大值的 20%
        init_iso = 0.2 * max(abs(W(:,:,:,1)), [], 'all');
    end
    
    % === 创建图形界面 ===
    hFig = figure('Name', 'Wannier Orbital Visualizer (Phase Colored)', ...
                  'Color', 'w', ...
                  'NumberTitle', 'off', ...
                  'Units', 'normalized', ...
                  'Position', [0.1, 0.1, 0.6, 0.7]);
    
    % 创建绘图坐标轴
    hAx = axes('Parent', hFig, 'Position', [0.10, 0.25, 0.75, 0.7]);
    axis(hAx, 'vis3d');
    daspect(hAx, [1 1 1]); % 保持长宽比
    grid(hAx, 'on');
    box(hAx, 'on');
    view(hAx, 3);
    xlabel(hAx, 'X (nr1)');
    ylabel(hAx, 'Y (nr2)');
    zlabel(hAx, 'Z (nr3)');
    
    % 初始化状态
    state.n = 1;
    state.iso = init_iso;
    
    % === UI 控件 ===
    
    % 1. 轨道选择滑块
    uicontrol('Parent', hFig, 'Style', 'text', 'String', 'Orbital Index (n):', ...
              'Units', 'normalized', 'Position', [0.10, 0.12, 0.15, 0.04], ...
              'HorizontalAlignment', 'left', 'FontSize', 10, 'BackgroundColor', 'w');
          
    hSliderN = uicontrol('Parent', hFig, 'Style', 'slider', ...
                         'Min', 1, 'Max', max(1.1, n_wannier), 'Value', 1, ...
                         'SliderStep', [1/max(1, n_wannier-1), 10/max(1, n_wannier-1)], ...
                         'Units', 'normalized', 'Position', [0.10, 0.08, 0.3, 0.04], ...
                         'Callback', @onOrbitalChange);
    
    % 如果只有一个轨道，禁用滑块
    if n_wannier <= 1
        set(hSliderN, 'Enable', 'off', 'Max', 2); % Max must be > Min
    end
    
    hTextN = uicontrol('Parent', hFig, 'Style', 'text', 'String', '1', ...
                       'Units', 'normalized', 'Position', [0.41, 0.08, 0.05, 0.04], ...
                       'FontSize', 10, 'BackgroundColor', 'w');

    % 2. 等值面阈值滑块
    uicontrol('Parent', hFig, 'Style', 'text', 'String', 'Isovalue (Amp):', ...
              'Units', 'normalized', 'Position', [0.50, 0.12, 0.15, 0.04], ...
              'HorizontalAlignment', 'left', 'FontSize', 10, 'BackgroundColor', 'w');
    
    % 初始最大范围设为当前轨道最大值
    current_max = max(abs(W(:,:,:,1)), [], 'all');
    if current_max == 0, current_max = 1; end
    
    hSliderIso = uicontrol('Parent', hFig, 'Style', 'slider', ...
                           'Min', 0, 'Max', current_max, 'Value', state.iso, ...
                           'Units', 'normalized', 'Position', [0.50, 0.08, 0.3, 0.04], ...
                           'Callback', @onIsoChange);
                           
    hTextIso = uicontrol('Parent', hFig, 'Style', 'text', 'String', sprintf('%.4f', state.iso), ...
                         'Units', 'normalized', 'Position', [0.81, 0.08, 0.1, 0.04], ...
                         'FontSize', 10, 'BackgroundColor', 'w');

    % === 回调函数 ===
    
    function onOrbitalChange(src, ~)
        val = round(get(src, 'Value'));
        % 限制范围
        val = max(1, min(n_wannier, val));
        state.n = val;
        set(hTextN, 'String', num2str(val));
        
        % 切换轨道时，更新 Isovalue 滑块的范围以适应新数据的幅度
        vol = W(:,:,:,state.n);
        mag = abs(vol);
        new_max = max(mag, [], 'all');
        if new_max > 0
            set(hSliderIso, 'Max', new_max);
            % 如果当前 iso 超过新最大值，重置为 20%
            if state.iso > new_max
                state.iso = 0.2 * new_max;
                set(hSliderIso, 'Value', state.iso);
                set(hTextIso, 'String', sprintf('%.4f', state.iso));
            end
        end
        
        updatePlot();
    end

    function onIsoChange(src, ~)
        val = get(src, 'Value');
        state.iso = val;
        set(hTextIso, 'String', sprintf('%.4f', val));
        updatePlot();
    end

    function updatePlot()
        cla(hAx); % 清除旧图
        
        idx = state.n;
        iso = state.iso;
        
        % 1. 提取数据
        vol_data = W(:,:,:,idx);
        mag_data = abs(vol_data);
        phase_data = angle(vol_data); % [-pi, pi]
        
        % 2. 计算等值面 (Geometry)
        % 注意：使用 ndgrid 生成的 X,Y,Z 对应 mag_data 的维度
        fv = isosurface(X, Y, Z, mag_data, iso);
        
        if isempty(fv.vertices)
            title(hAx, sprintf('Orbital %d: No surface at isovalue %.4e', idx, iso));
            return;
        end
        
        % 3. 封闭等值面 (Optional: isocaps)
        % fc = isocaps(X, Y, Z, mag_data, iso);
        
        % 4. 计算颜色 (Phase Mapping)
        % 手动实现 isocolors 功能以避开 potential bugs
        verts = fv.vertices;
        if isempty(verts)
            cdata = [];
        else
            % 限制 vertices 范围以防止浮点误差导致的 index out of bounds
            % meshgrid X range: [1, nr1]
            % meshgrid Y range: [1, nr2]
            % meshgrid Z range: [1, nr3]
            % W is [nr2, nr1, nr3] because of permute [2 1 3]
            % X is Dim 2 (cols), Y is Dim 1 (rows)
            
            % Clamp X, Y, Z coords
            verts(:,1) = max(1, min(nr1, verts(:,1))); % X
            verts(:,2) = max(1, min(nr2, verts(:,2))); % Y
            verts(:,3) = max(1, min(nr3, verts(:,3))); % Z
            
            % 使用 interp3 插值相位数据
            % 注意：X, Y, Z 和 phase_data 已经是 meshgrid 格式
            cdata = interp3(X, Y, Z, phase_data, verts(:,1), verts(:,2), verts(:,3));
        end
        
        % 5. 绘制 Patch
        patch(hAx, fv, ...
              'FaceColor', 'interp', ...
              'EdgeColor', 'none', ...
              'FaceVertexCData', cdata, ...
              'SpecularStrength', 0.2, ...
              'DiffuseStrength', 0.8, ...
              'AmbientStrength', 0.3);
        
        % 6. 设置渲染属性
        colormap(hAx, 'hsv'); % 循环色图，适合相位
        % caxis 已经被 clim 替代，但为了兼容性使用 caxis 或 set CLim
        try
            clim(hAx, [-pi, pi]);
        catch
            caxis(hAx, [-pi, pi]);
        end
        
        % 添加颜色条
        cb = colorbar(hAx);
        ylabel(cb, 'Phase (-\pi to \pi)');
        
        % 灯光
        camlight(hAx, 'headlight');
        lighting(hAx, 'gouraud');
        
        title(hAx, sprintf('Wannier Orbital #%d (Iso=%.4f)', idx, iso));
        
        % 强制重绘
        drawnow limitrate;
    end

    % === 初始绘制 ===
    updatePlot();
end
