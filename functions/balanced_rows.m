function idx = balanced_rows(y, codes, maxRows, seed)
% BALANCED_ROWS Class-balanced row indices (at most maxRows in total).
rs = RandStream('mt19937ar', 'Seed', seed);
cap = floor(maxRows / numel(codes)); idx = cell(numel(codes), 1);
for k = 1:numel(codes)
    ik = find(y == codes(k));
    if numel(ik) > cap, ik = ik(randperm(rs, numel(ik), cap)); end
    idx{k} = ik;
end
idx = sort(vertcat(idx{:}));
end
