function [MV, CM, TH] = evaluate_windows(rec, pred, post, C)
% EVALUATE_WINDOWS Metrics of one predicted sequence in every analysis window (C.WINDOWS).
% MV: windows x metrics, CM: 5 x 5 x windows, TH: thresholds x 9 x windows.
nW = numel(C.WINDOWS);
MV = nan(nW, numel(C.METRICS)); CM = zeros(5, 5, nW); TH = nan(numel(C.TAU), 9, nW);
for w = 1:nW
    mask = rec.Valid; if C.WINDOWS(w) == "Night", mask = mask & rec.Night; end
    y = rec.Stage; y(~mask) = NaN;
    [MV(w, :), CM(:, :, w)] = stage_metrics(y, pred, post, C);
    if nargout > 2, TH(:, :, w) = threshold_metrics(y, post, C); end
end
end
