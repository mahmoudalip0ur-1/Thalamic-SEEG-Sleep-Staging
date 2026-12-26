function X = normalize_offline(X, valid)
% NORMALIZE_OFFLINE Robust z-score per channel and recording, 3-epoch smoothing, clipping at +/-8.
[nEp, nF, nCh] = size(X);
X2 = double(reshape(X, nEp, nF * nCh));
X2(~valid, :) = NaN;
q  = prctile(X2(valid, :), [25 50 75], 1);
sc = (q(3,:) - q(1,:)) / 1.349; sc(~(sc > 0)) = NaN;
Z = (X2 - q(2,:)) ./ sc;
Z = movmean(Z, 3, 1, 'omitnan');
Z = max(min(Z, 8), -8);
Z(~isfinite(Z)) = 0;
X = reshape(single(Z), nEp, nF, nCh);
end
