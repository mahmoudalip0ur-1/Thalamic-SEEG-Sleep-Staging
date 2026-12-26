function DR = random_subsets(n, k, nd, rs)
% RANDOM_SUBSETS Up to nd random k-subsets of 1..n (all subsets when fewer exist).
if k >= n, DR = 1:n; return; end
if gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) <= log(nd), DR = nchoosek(1:n, k); return; end
DR = zeros(nd, k); for q = 1:nd, DR(q, :) = sort(randperm(rs, n, k)); end
end
