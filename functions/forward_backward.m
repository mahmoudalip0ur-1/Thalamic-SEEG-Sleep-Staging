function g = forward_backward(E, A, p0)
% FORWARD_BACKWARD Smoothed stage posteriors of the hidden Markov model (inputs as VITERBI).
[T, K] = size(E);
E(~all(isfinite(E), 2), :) = 1;
al = zeros(T, K); a = p0 .* E(1, :); al(1, :) = a / sum(a);
for t = 2:T, a = (al(t-1, :) * A) .* E(t, :); al(t, :) = a / max(sum(a), realmin); end
be = ones(T, K);
for t = T-1:-1:1, b = (A * (E(t+1, :) .* be(t+1, :))')'; be(t, :) = b / max(sum(b), realmin); end
g = al .* be; g = g ./ max(sum(g, 2), realmin);
end
