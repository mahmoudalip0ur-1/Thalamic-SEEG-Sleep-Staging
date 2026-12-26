function F = sleepseeg_features(X)
% SLEEPSEEG_FEATURES The 24 wavelet and multifractal features of SleepSEEG.
% X: 8192 samples x epochs (256 Hz, mean removed). F: 24 x epochs.
% Adapted from SleepSEEG (N. von Ellenrieder, doi:10.5281/zenodo.15065944, CC BY 4.0);
% change: column-wise computation of many epochs at once.
J = 8; nd = 5;
l = [.22641898 .85394354 1.02432694 .19576696 -.34265671 -.04560113 .10970265 -.0088268 -.01779187 .00471742793]';
h = flipud(l) .* (-1).^(0:2*nd-1)';
n = 2^J * floor(size(X,1) * 2^-J); X = X(1:n, :); m = size(X, 2);
laa = zeros(n/2, m); Cc = zeros(3, J, m); b = ones(J, 1); mwc = zeros(3*J, m);
for jj = 1:J
    d = filter(h, 1, X); lea = d(1:2:end, :);
    X = filter(l, 1, X); X = X(1:2:end, :);
    r1 = nd + ceil(256/2^jj); r2 = max(ceil(256/2^jj) - nd, 0);
    mm = abs(lea(r1:end-r2, :));
    mwc(jj, :) = log(mean(mm, 1)); mwc(jj+J, :) = sum(mm.^2, 1); mwc(jj+2*J, :) = log(std(mm, 0, 1));
    z = zeros(1, m);
    lea = abs([z; lea; z]); lea = max(max(lea(1:end-2, :), lea(2:end-1, :)), lea(3:end, :));
    lea = max(lea, laa); laa = max(lea(1:2:end, :), lea(2:2:end, :));
    lea = lea(r1:end-r2, :);
    le = log(lea); u1 = mean(le, 1); u2 = mean(le.^2, 1); u3 = mean(le.^3, 1);
    Cc(:, jj, :) = reshape([u1; u2 - u1.^2; u3 - 3*u1.*u2 + 2*u1.^3], 3, 1, m);
    b(jj) = size(lea, 1);
end
sc = 2:6; Cs = Cc(:, sc, :); bs = b(sc);
V0 = sum(bs); V1 = sc*bs; V2 = sc.^2*bs;
w = bs .* ((V0*sc' - V1) ./ (V0*V2 - V1^2));
f = [log2(exp(1)) * reshape(sum(Cs .* reshape(w, 1, 5), 2), 3, m); mwc];
f([4 4+J 4+2*J], :) = [];
J = J - 1;
E = f(J+4:2*J+3, :); f(J+4:2*J+3, :) = log10(E ./ sum(E, 1));
F = f;
end
