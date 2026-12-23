function [k_path, path_dist, node_locs, path_labels] = wi_build_k_path(k_points)
num_nodes = size(k_points, 1);
path_nodes = cell2mat(k_points(:, 1:3));
path_labels = k_points(:, 5);
segment_counts = cell2mat(k_points(1:end-1, 4));
if any(segment_counts < 2) || any(segment_counts ~= round(segment_counts))
    error('compare_w90_bands:BadKPath', ...
        'Each k-path segment must contain an integer number of at least 2 points.');
end

nk_path = sum(segment_counts) - max(num_nodes - 2, 0);
k_path = zeros(nk_path, 3);
path_dist = zeros(nk_path, 1);
node_locs = zeros(1, num_nodes);
current_dist = 0;
cursor = 1;

for i = 1:(num_nodes - 1)
    k_start = path_nodes(i, :);
    k_stop = path_nodes(i + 1, :);
    n_points = segment_counts(i);
    segment_length = norm(k_stop - k_start);
    t = linspace(0, 1, n_points)';
    if i > 1
        t = t(2:end);
    end
    indices = cursor:(cursor + numel(t) - 1);
    k_path(indices, :) = k_start + t .* (k_stop - k_start);
    path_dist(indices) = current_dist + t * segment_length;
    cursor = indices(end) + 1;
    current_dist = current_dist + segment_length;
    node_locs(i + 1) = current_dist;
end
end
