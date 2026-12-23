function [output_file, iso_info] = plot_cube_isosurfaces_shared_ratio(varargin)
%PLOT_CUBE_ISOSURFACES_SHARED_RATIO Render Cube files with one shared ratio.
%
% [output_file, iso_info] = plot_cube_isosurfaces_shared_ratio()
% [output_file, iso_info] = plot_cube_isosurfaces_shared_ratio('IsoRatio', 0.12)
%
% All orbitals use the same isovalue ratio. When IsoRatio is empty, the
% function first estimates a safe adaptive ratio for each Cube file and then
% uses the largest one as the shared ratio.

    if ~isempty(varargin) && isnumeric(varargin{1}) && isscalar(varargin{1})
        varargin = [{'IsoRatio'}, varargin];
    end

    parser = inputParser;
    addParameter(parser, 'IsoRatio', [], ...
        @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x > 0 && x < 1));
    addParameter(parser, 'TargetMass', 0.82, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
    addParameter(parser, 'MinRatio', 0.04, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
    addParameter(parser, 'MaxRatio', 0.75, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
    addParameter(parser, 'SmoothSize', 5, ...
        @(x) isnumeric(x) && isscalar(x) && x >= 1);
    addParameter(parser, 'SmoothSigma', 0.85, ...
        @(x) isnumeric(x) && isscalar(x) && x >= 0);
    addParameter(parser, 'OutputPrefix', 'cube_isosurfaces_shared_ratio', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));
    addParameter(parser, 'Resolution', 450, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'MaxFiles', Inf, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'AtomScale', 0.20, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'BondRadius', 0.055, ...
        @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(parser, 'CenterPeriodic', true, ...
        @(x) islogical(x) || (isnumeric(x) && isscalar(x)));
    addParameter(parser, 'MinComponentFraction', 0.08, ...
        @(x) isnumeric(x) && isscalar(x) && x >= 0 && x < 1);
    addParameter(parser, 'Visible', 'off', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));
    parse(parser, varargin{:});
    options = parser.Results;

    cube_files = dir('*.cube');
    if isempty(cube_files)
        error('plot_cube_isosurfaces:NoCubeFiles', ...
            'No *.cube files were found in the current folder: %s', pwd);
    end
    [~, order] = sort({cube_files.name});
    cube_files = cube_files(order);
    if isfinite(options.MaxFiles)
        cube_files = cube_files(1:min(numel(cube_files), options.MaxFiles));
    end

    n_cube = numel(cube_files);
    cubes = cell(n_cube, 1);
    iso_info = repmat(struct( ...
        'filename', '', ...
        'isovalue', NaN, ...
        'ratio', NaN, ...
        'max_abs', NaN, ...
        'is_positive_only', false), n_cube, 1);

    candidate_ratios = NaN(n_cube, 1);
    max_abs_values = NaN(n_cube, 1);
    positive_only_flags = false(n_cube, 1);

    for index = 1:n_cube
        cubes{index} = read_cube_file(cube_files(index).name);
        if options.CenterPeriodic
            cubes{index} = center_periodic_cube(cubes{index});
        end
        cubes{index}.smooth_values = smooth_cube_values( ...
            cubes{index}.values, options.SmoothSize, options.SmoothSigma);
        [~, candidate_ratios(index)] = choose_isovalue( ...
            cubes{index}.smooth_values, options);
        max_abs_values(index) = max(abs(cubes{index}.smooth_values(:)));
        positive_only_flags(index) = ...
            min(cubes{index}.smooth_values(:)) >= -1e-12;
    end

    if ~isempty(options.IsoRatio)
        shared_ratio = options.IsoRatio;
    else
        finite_ratios = candidate_ratios(isfinite(candidate_ratios));
        if isempty(finite_ratios)
            error('plot_cube_isosurfaces_shared_ratio:NoFiniteRatio', ...
                'Could not determine a finite shared isovalue ratio.');
        end
        shared_ratio = max(finite_ratios);
    end

    for index = 1:n_cube
        iso_info(index).filename = cube_files(index).name;
        iso_info(index).isovalue = shared_ratio * max_abs_values(index);
        iso_info(index).ratio = shared_ratio;
        iso_info(index).max_abs = max_abs_values(index);
        iso_info(index).is_positive_only = positive_only_flags(index);
    end

    output_file = make_output_filename(options.OutputPrefix, shared_ratio, ...
        isempty(options.IsoRatio));

    [n_rows, n_cols] = choose_tile_grid(n_cube);
    fig_width = max(900, 330 * n_cols);
    fig_height = max(700, 330 * n_rows);
    fig = figure('Color', 'w', 'Visible', char(options.Visible), ...
        'Units', 'pixels', 'Position', [100, 100, fig_width, fig_height]);
    layout = tiledlayout(fig, n_rows, n_cols, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    for index = 1:n_cube
        ax = nexttile(layout);
        render_one_cube(ax, cubes{index}, iso_info(index), index, n_cube, ...
            options);
    end

    title(layout, sprintf('Cube isosurfaces, shared isovalue ratio %s', ...
        format_ratio_summary([iso_info.ratio])), ...
        'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold');

    exportgraphics(fig, output_file, 'Resolution', options.Resolution);
    fprintf('Cube isosurface image written to %s\n', fullfile(pwd, output_file));
    fprintf('Selected isovalue ratio: %s\n', ...
        format_ratio_summary([iso_info.ratio]));
end

function cube = read_cube_file(filename)
    fid = fopen(filename, 'r');
    if fid == -1
        error('plot_cube_isosurfaces:CannotOpenCube', ...
            'Cannot open Cube file %s.', filename);
    end
    cleanup = onCleanup(@() fclose(fid));

    title_line = fgetl(fid);
    comment_line = fgetl(fid);
    atom_line = sscanf(fgetl(fid), '%f');
    if numel(atom_line) < 4
        error('plot_cube_isosurfaces:BadCubeHeader', ...
            'Cube file %s has an invalid atom/origin line.', filename);
    end
    natoms = abs(round(atom_line(1)));
    origin = atom_line(2:4).';

    grid_size = zeros(1, 3);
    step_vectors = zeros(3, 3);
    for axis_index = 1:3
        line_values = sscanf(fgetl(fid), '%f');
        if numel(line_values) < 4
            error('plot_cube_isosurfaces:BadCubeGrid', ...
                'Cube file %s has an invalid grid line.', filename);
        end
        grid_size(axis_index) = abs(round(line_values(1)));
        step_vectors(axis_index, :) = line_values(2:4).';
    end

    atoms = zeros(natoms, 5);
    for atom_index = 1:natoms
        line_values = sscanf(fgetl(fid), '%f');
        if numel(line_values) < 5
            error('plot_cube_isosurfaces:BadCubeAtoms', ...
                'Cube file %s has an invalid atom line.', filename);
        end
        atoms(atom_index, :) = line_values(1:5).';
    end

    raw_values = fscanf(fid, '%f');
    expected_values = prod(grid_size);
    if numel(raw_values) ~= expected_values
        error('plot_cube_isosurfaces:BadCubeDataLength', ...
            'Cube file %s contains %d values; expected %d.', ...
            filename, numel(raw_values), expected_values);
    end

    z_fastest_values = reshape(raw_values, ...
        grid_size(3), grid_size(2), grid_size(1));
    values = permute(z_fastest_values, [3, 2, 1]);

    cube = struct();
    cube.filename = filename;
    cube.title = title_line;
    cube.comment = comment_line;
    cube.natoms = natoms;
    cube.origin = origin;
    cube.grid_size = grid_size;
    cube.step_vectors = step_vectors;
    cube.atoms = atoms;
    cube.values = values;
    cube.atomic_numbers = atoms(:, 1);
    cube.atom_coords = atoms(:, 3:5);
    [cube.X, cube.Y, cube.Z] = make_cube_coordinates( ...
        origin, step_vectors, grid_size);
end

function cube = center_periodic_cube(cube)
    if isempty(cube.atom_coords)
        return;
    end

    cell_vectors = cube.step_vectors .* cube.grid_size(:);
    if abs(det(cell_vectors)) < 1e-12
        warning('plot_cube_isosurfaces:SingularCell', ...
            'Cube file %s has a singular cell; periodic centering skipped.', ...
            cube.filename);
        return;
    end

    frac_atoms = (cube.atom_coords - cube.origin) / cell_vectors;
    wrapped_atoms = mod(frac_atoms, 1);
    reference = wrapped_atoms(1, :);
    delta = wrapped_atoms - reference;
    delta(delta > 0.5) = delta(delta > 0.5) - 1;
    delta(delta < -0.5) = delta(delta < -0.5) + 1;
    unwrapped_atoms = reference + delta;

    center_frac = mean(unwrapped_atoms, 1);
    center_cart = cube.origin + center_frac * cell_vectors;
    target_index = floor(cube.grid_size / 2);
    current_index = round(mod(center_frac, 1) .* cube.grid_size);
    current_index = mod(current_index, cube.grid_size);
    shift_index = target_index - current_index;

    cube.values = circshift(cube.values, shift_index);

    target_frac = target_index ./ cube.grid_size;
    cube.origin = center_cart - target_frac * cell_vectors;
    cube.atom_coords = center_cart + (unwrapped_atoms - center_frac) * cell_vectors;
    cube.atoms(:, 3:5) = cube.atom_coords;
    [cube.X, cube.Y, cube.Z] = make_cube_coordinates( ...
        cube.origin, cube.step_vectors, cube.grid_size);
end

function [X, Y, Z] = make_cube_coordinates(origin, step_vectors, grid_size)
    [i1, i2, i3] = ndgrid(0:grid_size(1)-1, ...
        0:grid_size(2)-1, 0:grid_size(3)-1);
    X = origin(1) + i1 * step_vectors(1, 1) + ...
        i2 * step_vectors(2, 1) + i3 * step_vectors(3, 1);
    Y = origin(2) + i1 * step_vectors(1, 2) + ...
        i2 * step_vectors(2, 2) + i3 * step_vectors(3, 2);
    Z = origin(3) + i1 * step_vectors(1, 3) + ...
        i2 * step_vectors(2, 3) + i3 * step_vectors(3, 3);
end

function [n_rows, n_cols] = choose_tile_grid(n_items)
    target_aspect = 1.6;
    best_score = Inf;
    n_rows = 1;
    n_cols = n_items;
    for cols = 1:n_items
        rows = ceil(n_items / cols);
        empty_tiles = rows * cols - n_items;
        aspect = cols / rows;
        score = abs(aspect - target_aspect) + 0.35 * empty_tiles;
        if score < best_score
            best_score = score;
            n_rows = rows;
            n_cols = cols;
        end
    end
end

function smooth_values = smooth_cube_values(values, smooth_size, smooth_sigma)
    if smooth_sigma <= 0 || smooth_size <= 1
        smooth_values = values;
        return;
    end

    smooth_size = max(3, 2 * floor(double(smooth_size) / 2) + 1);
    try
        smooth_values = smooth3(values, 'gaussian', ...
            [smooth_size, smooth_size, smooth_size], smooth_sigma);
    catch
        smooth_values = values;
    end
end

function [iso_value, iso_ratio] = choose_isovalue(values, options)
    max_abs = max(abs(values(:)));
    if max_abs <= 0 || ~isfinite(max_abs)
        iso_value = NaN;
        iso_ratio = NaN;
        return;
    end

    if ~isempty(options.IsoRatio)
        iso_ratio = options.IsoRatio;
    else
        iso_ratio = ratio_from_target_mass(values, options.TargetMass);
        iso_ratio = min(max(iso_ratio, options.MinRatio), options.MaxRatio);
        iso_ratio = avoid_boundary_cut_ratio(values, iso_ratio, ...
            options.MaxRatio);
    end
    iso_value = iso_ratio * max_abs;
end

function ratio = ratio_from_target_mass(values, target_mass)
    amplitudes = abs(values(:));
    weights = amplitudes.^2;
    total_weight = sum(weights);
    max_abs = max(amplitudes);
    if max_abs <= 0 || total_weight <= 0
        ratio = 0.12;
        return;
    end
    [sorted_amplitudes, order] = sort(amplitudes, 'descend');
    cumulative_mass = cumsum(weights(order)) / total_weight;
    first_index = find(cumulative_mass >= target_mass, 1, 'first');
    ratio = sorted_amplitudes(first_index) / max_abs;
end

function ratio = avoid_boundary_cut_ratio(values, ratio, max_ratio)
    max_abs = max(abs(values(:)));
    if max_abs <= 0
        return;
    end

    for attempt = 1:20
        mask = abs(values) >= ratio * max_abs;
        if ~touches_boundary(mask)
            return;
        end
        ratio = min(max_ratio, ratio * 1.20);
        if ratio >= max_ratio
            mask = abs(values) >= ratio * max_abs;
            if touches_boundary(mask)
                warning('plot_cube_isosurfaces:BoundaryTouchingIsoSurface', ...
                    ['The selected isosurface still touches the Cube ', ...
                    'boundary at ratio %.3f. Increase MaxRatio or use a ', ...
                    'larger Cube grid if you need a fully closed surface.'], ...
                    ratio);
            end
            return;
        end
    end
end

function flag = touches_boundary(mask)
    flag = any(mask(1, :, :), 'all') || any(mask(end, :, :), 'all') || ...
        any(mask(:, 1, :), 'all') || any(mask(:, end, :), 'all') || ...
        any(mask(:, :, 1), 'all') || any(mask(:, :, end), 'all');
end

function render_one_cube(ax, cube, info, ~, n_cube, options)
    cla(ax);
    hold(ax, 'on');
    axis(ax, 'equal');
    axis(ax, 'off');
    set(ax, 'Color', 'w', 'Clipping', 'on');

    surface_points = zeros(0, 3);
    if isfinite(info.isovalue) && info.isovalue > 0
        [surface_points, has_surface] = draw_orbital_surfaces(ax, cube, ...
            info.isovalue, info.is_positive_only, options.MinComponentFraction);
        if ~has_surface
            text(ax, 0.5, 0.5, 'no isosurface', ...
                'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'FontName', 'Arial', 'FontSize', 10);
        end
    end

    draw_ball_stick_model(ax, cube.atomic_numbers, cube.atom_coords, options);
    set_centered_limits(ax, cube.atom_coords, surface_points);

    view(ax, [-38, 24]);
    camproj(ax, 'perspective');
    camlight(ax, 'headlight');
    camlight(ax, -60, 30);
    lighting(ax, 'gouraud');
    material(ax, 'dull');

    [~, short_name, ~] = fileparts(cube.filename);
    title(ax, sprintf('%s  |  iso %.1f%%', short_name, 100 * info.ratio), ...
        'Interpreter', 'none', 'FontName', 'Arial', ...
        'FontSize', max(8, min(11, 13 - 0.15 * n_cube)), ...
        'FontWeight', 'normal');
end

function [all_vertices, has_surface] = draw_orbital_surfaces( ...
        ax, cube, iso_value, is_positive_only, min_component_fraction)
    all_vertices = zeros(0, 3);
    values = cube.smooth_values;

    if is_positive_only
        fv = isosurface(cube.X, cube.Y, cube.Z, values, iso_value);
        all_vertices = draw_patch_if_nonempty(ax, cube, fv, ...
            [0.85, 0.35, 0.12], 0.76, all_vertices, ...
            min_component_fraction);
        has_surface = ~isempty(all_vertices);
        return;
    end

    fv_pos = isosurface(cube.X, cube.Y, cube.Z, values, iso_value);
    all_vertices = draw_patch_if_nonempty(ax, cube, fv_pos, ...
        [0.82, 0.16, 0.12], 0.70, all_vertices, min_component_fraction);

    fv_neg = isosurface(cube.X, cube.Y, cube.Z, values, -iso_value);
    all_vertices = draw_patch_if_nonempty(ax, cube, fv_neg, ...
        [0.96, 0.74, 0.12], 0.70, all_vertices, min_component_fraction);

    has_surface = ~isempty(all_vertices);
end

function all_vertices = draw_patch_if_nonempty(ax, cube, fv, face_color, ...
        alpha_value, all_vertices, min_component_fraction)
    if isempty(fv.vertices) || isempty(fv.faces)
        return;
    end
    if size(fv.faces, 1) > 12000
        fv = reducepatch(fv, 12000);
    end
    fv = filter_surface_components(fv, min_component_fraction);
    if isempty(fv.vertices) || isempty(fv.faces)
        return;
    end
    patch_handle = patch(ax, fv, ...
        'FaceColor', face_color, ...
        'EdgeColor', 'none', ...
        'FaceAlpha', alpha_value, ...
        'SpecularStrength', 0.18, ...
        'DiffuseStrength', 0.80, ...
        'AmbientStrength', 0.35);
    try
        isonormals(cube.X, cube.Y, cube.Z, cube.smooth_values, patch_handle);
    catch
    end
    all_vertices = [all_vertices; fv.vertices];
end

function fv = filter_surface_components(fv, min_fraction)
    if min_fraction <= 0 || size(fv.faces, 1) < 2
        return;
    end

    try
        faces = fv.faces;
        vertices = fv.vertices;
        n_faces = size(faces, 1);
        n_vertices = size(vertices, 1);
        face_ids = repmat((1:n_faces).', 3, 1);
        vertex_face = sparse(faces(:), face_ids, true, n_vertices, n_faces);
        adjacency = vertex_face.' * vertex_face;
        bins = conncomp(graph(adjacency), 'OutputForm', 'vector');

        v1 = vertices(faces(:, 1), :);
        v2 = vertices(faces(:, 2), :);
        v3 = vertices(faces(:, 3), :);
        face_area = 0.5 * sqrt(sum(cross(v2 - v1, v3 - v1, 2).^2, 2));
        component_area = accumarray(bins(:), face_area(:));
        max_area = max(component_area);
        keep_components = find(component_area >= min_fraction * max_area);
        if isempty(keep_components)
            [~, keep_components] = max(component_area);
        end

        keep_faces = ismember(bins, keep_components);
        faces = faces(keep_faces, :);
        used_vertices = unique(faces(:));
        vertex_map = zeros(n_vertices, 1);
        vertex_map(used_vertices) = 1:numel(used_vertices);
        fv.vertices = vertices(used_vertices, :);
        fv.faces = vertex_map(faces);
    catch
    end
end

function draw_ball_stick_model(ax, atomic_numbers, coords, options)
    if isempty(coords)
        return;
    end

    radii = arrayfun(@covalent_radius_bohr, atomic_numbers);
    bonds = infer_bonds(coords, radii);
    for bond_index = 1:size(bonds, 1)
        draw_cylinder_between(ax, coords(bonds(bond_index, 1), :), ...
            coords(bonds(bond_index, 2), :), options.BondRadius, ...
            [0.55, 0.55, 0.55]);
    end

    for atom_index = 1:size(coords, 1)
        color = atom_color(atomic_numbers(atom_index));
        atom_radius = max(0.14, options.AtomScale * radii(atom_index));
        draw_sphere(ax, coords(atom_index, :), atom_radius, color);
    end
end

function bonds = infer_bonds(coords, radii)
    bonds = zeros(0, 2);
    for iatom = 1:size(coords, 1)
        for jatom = iatom+1:size(coords, 1)
            distance = norm(coords(iatom, :) - coords(jatom, :));
            cutoff = 1.25 * (radii(iatom) + radii(jatom));
            if distance > 0.20 && distance <= cutoff
                bonds(end + 1, :) = [iatom, jatom]; %#ok<AGROW>
            end
        end
    end
end

function draw_sphere(ax, center, radius, color)
    [sx, sy, sz] = sphere(28);
    surf(ax, center(1) + radius * sx, center(2) + radius * sy, ...
        center(3) + radius * sz, ...
        'FaceColor', color, 'EdgeColor', 'none', ...
        'SpecularStrength', 0.22, 'DiffuseStrength', 0.72, ...
        'AmbientStrength', 0.35);
end

function draw_cylinder_between(ax, point_a, point_b, radius, color)
    direction = point_b - point_a;
    length_ab = norm(direction);
    if length_ab <= eps
        return;
    end

    [cx, cy, cz] = cylinder(radius, 18);
    cz = cz * length_ab;
    local_points = [cx(:), cy(:), cz(:)];
    rotation_matrix = local_to_global_rotation(direction / length_ab);
    rotated = local_points * rotation_matrix.';
    x = reshape(rotated(:, 1) + point_a(1), size(cx));
    y = reshape(rotated(:, 2) + point_a(2), size(cy));
    z = reshape(rotated(:, 3) + point_a(3), size(cz));
    surf(ax, x, y, z, 'FaceColor', color, 'EdgeColor', 'none', ...
        'SpecularStrength', 0.15, 'DiffuseStrength', 0.80, ...
        'AmbientStrength', 0.35);
end

function rotation_matrix = local_to_global_rotation(unit_direction)
    z_axis = unit_direction(:);
    helper = [0; 0; 1];
    if abs(dot(z_axis, helper)) > 0.95
        helper = [0; 1; 0];
    end
    x_axis = cross(helper, z_axis);
    x_axis = x_axis / norm(x_axis);
    y_axis = cross(z_axis, x_axis);
    rotation_matrix = [x_axis, y_axis, z_axis];
end

function set_centered_limits(ax, atom_coords, surface_points)
    if isempty(atom_coords)
        all_points = surface_points;
        center = mean(all_points, 1);
    else
        all_points = [atom_coords; surface_points];
        center = mean(atom_coords, 1);
    end
    if isempty(all_points) || any(~isfinite(all_points(:)))
        return;
    end

    span = max(abs(all_points - center), [], 1);
    half_width = max(span);
    if ~isfinite(half_width) || half_width <= 0
        half_width = 2.0;
    end
    half_width = half_width * 1.10 + 0.25;
    xlim(ax, center(1) + [-half_width, half_width]);
    ylim(ax, center(2) + [-half_width, half_width]);
    zlim(ax, center(3) + [-half_width, half_width]);
end

function radius = covalent_radius_bohr(atomic_number)
    radii_angstrom = [ ...
        0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58, ...
        1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06, 2.03, 1.76, ...
        1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, ...
        1.22, 1.20, 1.19, 1.20, 1.20, 1.16];
    index = round(atomic_number);
    if index >= 1 && index <= numel(radii_angstrom)
        radius_angstrom = radii_angstrom(index);
    else
        radius_angstrom = 1.20;
    end
    radius = radius_angstrom / 0.52917721092;
end

function color = atom_color(~)
    color = [0.02, 0.09, 0.36];
end

function output_file = make_output_filename(prefix, ratios, is_auto)
    if is_auto
        ratio_label = sprintf('auto_%s', format_ratio_range_for_file(ratios));
    else
        ratio_label = format_ratio_for_file(ratios(1));
    end
    output_file = sprintf('%s_iso_%s.png', char(prefix), ratio_label);
end

function text = format_ratio_summary(ratios)
    ratios = ratios(isfinite(ratios));
    if isempty(ratios)
        text = 'unknown';
    elseif max(ratios) - min(ratios) < 1e-8
        text = sprintf('%.1f%%', 100 * ratios(1));
    else
        text = sprintf('%.1f-%.1f%%', 100 * min(ratios), ...
            100 * max(ratios));
    end
end

function text = format_ratio_range_for_file(ratios)
    ratios = ratios(isfinite(ratios));
    if isempty(ratios)
        text = 'unknown';
    else
        text = sprintf('%s-%s', format_ratio_for_file(min(ratios)), ...
            format_ratio_for_file(max(ratios)));
    end
end

function text = format_ratio_for_file(ratio)
    text = sprintf('%.1fpct', 100 * ratio);
    text = strrep(text, '.', 'p');
end
