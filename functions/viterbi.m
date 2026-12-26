function path = viterbi(E, A, p0)
% VITERBI Most likely stage sequence.
% E: epochs x stages emission scores, A: transition matrix, p0: initial probabilities.
% Epochs without data carry no evidence (uniform emission).
[T, K] = size(E);
E(~all(isfinite(E), 2), :) = 1;
lE = log(max(E, 1e-12)); lA = log(max(A, 1e-12));
dl = zeros(T, K); psi = zeros(T, K, 'uint8');
dl(1, :) = log(max(p0, 1e-12)) + lE(1, :);
for t = 2:T
    [m, ix] = max(dl(t-1, :)' + lA, [], 1);
    dl(t, :) = m + lE(t, :); psi(t, :) = ix;
end
path = zeros(T, 1); [~, path(T)] = max(dl(T, :));
for t = T-1:-1:1, path(t) = psi(t+1, path(t+1)); end
end
