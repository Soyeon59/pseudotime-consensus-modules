function step04_cluster_and_match(workDir, nIter, nClusters, savePlots)
%STEP04_CLUSTER_AND_MATCH Cluster genes along pseudotime and match clusters to reference profiles.
%
%   step04_cluster_and_match('work', 2000)
%
%   For every subsample run:
%     1. load the MAGIC-imputed matrix (genes x cells, cells in pseudotime order)
%     2. z-score each gene across cells
%     3. Ward hierarchical clustering of genes into nClusters (default 12) clusters
%     4. summarize each cluster by its median profile and z-score it
%     5. Pearson correlation of each cluster profile with the five reference
%        profiles from build_reference_profiles()
%
%   Output per run (in <workDir>/runs/<i>/):
%     gene_clusters.csv          GeneName, Cluster (C01..C12)
%     reference_correlation.csv  nClusters x 7: r(R1..R5), max r, index of best reference
%     clustered_heatmap.png      (if savePlots)

if nargin < 1 || isempty(workDir),   workDir = 'work'; end
if nargin < 2 || isempty(nIter),     nIter = 2000;     end
if nargin < 3 || isempty(nClusters), nClusters = 12;   end
if nargin < 4 || isempty(savePlots), savePlots = true; end

cmap = blue_white_red(256);

for i = 1:nIter
    runDir = fullfile(workDir, 'runs', num2str(i));
    rng(123);

    T = readtable(fullfile(runDir, 'magic_imputed_sorted.csv'), ...
        'ReadRowNames', true, 'VariableNamingRule', 'preserve');
    geneNames = T.Properties.RowNames;
    X = zscore(T{:, :}, 0, 2);               % standardize each gene across cells

    % Ward clustering of genes
    Z = linkage(X, 'ward');
    clusterIdx = cluster(Z, 'maxclust', nClusters);
    members = arrayfun(@(k) find(clusterIdx == k), (1:nClusters)', 'UniformOutput', false);

    % Median profile per cluster, then z-scored
    profiles = zeros(nClusters, size(X, 2));
    for k = 1:nClusters
        profiles(k, :) = median(X(members{k}, :), 1);
    end
    profiles = zscore(profiles, 0, 2);

    % Correlation with reference profiles
    ref = build_reference_profiles(size(X, 2), 'binary');
    r = corr(profiles', ref', 'Type', 'Pearson');      % nClusters x 5
    [maxR, bestRef] = max(r, [], 2);
    writematrix([r, maxR, bestRef], fullfile(runDir, 'reference_correlation.csv'));

    % Gene-to-cluster table
    labels = arrayfun(@(k) sprintf('C%02d', k), clusterIdx, 'UniformOutput', false);
    writetable(table(geneNames, labels, 'VariableNames', {'GeneName', 'Cluster'}), ...
        fullfile(runDir, 'gene_clusters.csv'));

    if savePlots
        order = vertcat(members{:});
        fig = figure('Visible', 'off');
        imagesc(X(order, :), [-2 2]);
        colormap(fig, cmap);
        hold on;
        bounds = cumsum(cellfun(@numel, members));
        for b = bounds(1:end-1)'
            yline(b + 0.5, 'k', 'LineWidth', 1.5);
        end
        hold off;
        xlabel('cells (pseudotime order)'); ylabel('genes (by cluster)');
        exportgraphics(fig, fullfile(runDir, 'clustered_heatmap.png'));
        close(fig);
    end

    fprintf('clustering %d / %d\n', i, nIter);
end
end

function cmap = blue_white_red(n)
half = floor(n / 2);
up = linspace(0, 1, half)';
down = linspace(1, 0, n - half)';
cmap = [[up; ones(n - half, 1)], [up; down], [ones(half, 1); down]];
end
