function ref = make_ref_profile(n_cell, type)
% reference gene profiles along pseudotime (5 x n_cell)
% type : 'binary' (ref2, used in step 04) or 'signed' (ref)
%
%           seg1 seg2 seg3 seg4
% binary R1   1    0    0    0
%        R2   0    1    0    0
%        R3   0    0    1    0
%        R4   0    0    1    1
%        R5   0    0    0    1
%
% segment boundaries from the original 3000-cell subsamples
% (1-1492, 1493-2073, 2074-2779, 2780-3000), rescaled to n_cell

if nargin < 2
    type = 'binary';
end

boundaries = [0, 1492, 2073, 2779, 3000] / 3000;

if strcmp(type, 'binary')
    ranges = [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 1 1; 0 0 0 1];
else
    ranges = [1 0 -1 -1; -0.5 1 0 -0.5; -1 0 1 0; -1 0 1 1; -0.5 0 0 1];
end

edges = round(boundaries * n_cell);
ref = zeros(5, n_cell);
for j = 1:4
    ref(:, edges(j)+1:edges(j+1)) = repmat(ranges(:, j), 1, edges(j+1) - edges(j));
end
end
