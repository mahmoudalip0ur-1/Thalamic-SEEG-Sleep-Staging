function D = hfd_blocks(Xb, kmax)
% HFD_BLOCKS Higuchi fractal dimension of every column.
N = size(Xb, 1);
L = zeros(kmax, size(Xb, 2));
for k = 1:kmax
    Lk = 0;
    for m = 1:k
        idx = m:k:N; nI = numel(idx) - 1;
        Lk = Lk + sum(abs(diff(Xb(idx, :), 1, 1)), 1) * ((N - 1) / (nI * k)) / k;
    end
    L(k, :) = Lk / k;
end
lk = log(1 ./ (1:kmax))'; lk = lk - mean(lk);
lL = log(max(L, realmin)); lL = lL - mean(lL, 1);
D = (lk' * lL) / sum(lk.^2);
end
