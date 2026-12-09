function ref = build_reference_profiles(nCells, variant)
%BUILD_REFERENCE_PROFILES Piecewise-constant reference expression patterns along pseudotime.
%
%   ref = build_reference_profiles(nCells)            % 'binary' profiles (used in step 04)
%   ref = build_reference_profiles(nCells, 'signed')
%
%   Returns a 5 x nCells matrix. Pseudotime is split into four segments, and
%   each of the five reference profiles (R1-R5) has one value per segment:
%
%              seg1   seg2   seg3   seg4
%   binary R1    1      0      0      0     early
%          R2    0      1      0      0     early-intermediate
%          R3    0      0      1      0     late-intermediate
%          R4    0      0      1      1     late, sustained
%          R5    0      0      0      1     terminal
%
%   The segment boundaries were set from where cell states change along
%   pseudotime in the original 3,000-cell subsamples (cells 1-1492, 1493-2073,
%   2074-2779, 2780-3000). They are stored as fractions and rescaled to nCells,
%   so subsamples with slightly more or fewer cells still get a profile of the
%   right length. Adjust SEGMENT_FRACTIONS for a different dataset.

if nargin < 2
    variant = 'binary';
end

SEGMENT_FRACTIONS = [0, 1492, 2073, 2779, 3000] / 3000;

switch lower(variant)
    case 'binary'
        levels = [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 1 1; 0 0 0 1];
    case 'signed'
        levels = [1 0 -1 -1; -0.5 1 0 -0.5; -1 0 1 0; -1 0 1 1; -0.5 0 0 1];
    otherwise
        error('variant must be ''binary'' or ''signed''.');
end

edges = round(SEGMENT_FRACTIONS * nCells);
ref = zeros(size(levels, 1), nCells);
for s = 1:numel(edges) - 1
    cols = edges(s) + 1:edges(s + 1);
    ref(:, cols) = repmat(levels(:, s), 1, numel(cols));
end
end
