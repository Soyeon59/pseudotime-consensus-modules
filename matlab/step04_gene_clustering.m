function step04_gene_clustering(work_dir, n_iter, numClusters, save_heatmap)
% 04. gene clustering along pseudotime + correlation with reference profiles
% for each run:
%   z-score genes -> ward clustering (12 clusters) -> median profile per cluster
%   -> pearson correlation with 5 reference profiles (make_ref_profile)
% output (work/runs/<i>/): gene_table_12_clusters.csv, correlation_matrix2.csv, clustered_heatmap.png
%
% step04_gene_clustering('work', 2000)

if nargin < 3, numClusters = 12; end
if nargin < 4, save_heatmap = true; end

% blue-white-red colormap
up = linspace(0, 1, 128)'; down = flipud(up);
hmap = [[up; ones(128,1)], [up; down], [ones(128,1); down]];

for i = 1:n_iter
    disp(i)
    folder_path = fullfile(work_dir, 'runs', num2str(i));
    rng(123);

    T = readtable(fullfile(folder_path, 'magic_imputed_sorted.csv'), 'ReadRowNames', true, 'VariableNamingRule', 'preserve');
    row_names = T.Properties.RowNames;

    % standardize genes across cells
    data_norm2 = zscore(T{:,:}, 0, 2);

    % ward clustering
    Z = linkage(data_norm2, 'ward');
    clusterIdx = cluster(Z, 'maxclust', numClusters);
    ind_clusters = cell(numClusters, 1);
    for j = 1:numClusters
        ind_clusters{j} = find(clusterIdx == j);
    end

    % median profile of each cluster
    result = zeros(numClusters, size(data_norm2, 2));
    for j = 1:numClusters
        result(j, :) = median(data_norm2(ind_clusters{j}, :), 1);
    end
    result_auto = zscore(result, 0, 2);

    % correlation with reference profiles
    ref2 = make_ref_profile(size(data_norm2, 2), 'binary');
    correlation_matrix2 = zeros(numClusters, 5);
    for j = 1:numClusters
        for k = 1:5
            correlation_matrix2(j, k) = corr(result_auto(j, :)', ref2(k, :)', 'Type', 'Pearson');
        end
    end
    [max_correlation2, max_index2] = max(correlation_matrix2, [], 2);
    correlation_matrix2 = [correlation_matrix2, max_correlation2, max_index2];
    writematrix(correlation_matrix2, fullfile(folder_path, 'correlation_matrix2.csv'));

    % gene clustering result
    cluster_label = arrayfun(@(k) sprintf('C%02d', k), clusterIdx, 'UniformOutput', false);
    gene_table = table(row_names, cluster_label, 'VariableNames', {'GeneName', 'Cluster'});
    writetable(gene_table, fullfile(folder_path, 'gene_table_12_clusters.csv'));

    % heatmap in cluster order
    if save_heatmap
        fig = figure('Visible', 'off');
        imagesc(data_norm2(vertcat(ind_clusters{:}), :), [-2 2]);
        colormap(fig, hmap);
        cumulative_rows = cumsum(cellfun(@length, ind_clusters));
        hold on;
        for j = 1:length(cumulative_rows) - 1
            yline(cumulative_rows(j) + 0.5, 'k', 'LineWidth', 1.5);
        end
        hold off;
        saveas(fig, fullfile(folder_path, 'clustered_heatmap.png'));
        close(fig);
    end
end
end
