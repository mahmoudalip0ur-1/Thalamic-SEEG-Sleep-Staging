function [mv, CM] = stage_metrics(yTrue, yPred, P, C)
% STAGE_METRICS Metrics of one predicted sequence, in the order of C.METRICS.
% Accuracy, kappa, macro-F1; one-vs-rest sensitivity, precision, F1, specificity and AUC for
% W, N1, N2, N3, REM and N2+N3 ("NREM"); expert stage of the false N2+N3 detections.
% A stage absent from the expert scoring gives NaN sensitivity and F1. CM: confusion matrix (rows = expert).
K = numel(C.STAGE_CODES); mv = nan(1, numel(C.METRICS)); CM = zeros(K);
yTrue = yTrue(:); yPred = yPred(:);
ok = isfinite(yTrue) & isfinite(yPred) & all(isfinite(P), 2);
[~, iT] = ismember(yTrue(ok), C.STAGE_CODES); [~, iP] = ismember(yPred(ok), C.STAGE_CODES); Pk = P(ok, :);
keep = iT > 0 & iP > 0; iT = iT(keep); iP = iP(keep); Pk = Pk(keep, :);
N = numel(iT); mv(1) = N; if N == 0, return; end
CM = accumarray([iT iP], 1, [K K]);
po = trace(CM) / N; pe = sum(sum(CM, 2) .* sum(CM, 1)') / N^2;
mv(2) = po; mv(3) = (po - pe) / max(1 - pe, eps);
sets = {1, 2, 3, 4, 5, [3 4]}; F1 = nan(1, 6); j = 5;
for d = 1:6
    S = sets{d}; tp = sum(sum(CM(S, S))); fn = sum(sum(CM(S, :))) - tp; fp = sum(sum(CM(:, S))) - tp; tn = N - tp - fn - fp;
    if tp + fn == 0, sens = NaN; f1 = NaN; else, sens = tp / (tp + fn); f1 = 2 * tp / (2 * tp + fp + fn); end
    prec = tp / (tp + fp); if tp + fp == 0, prec = NaN; end
    spec = tn / (tn + fp); if tn + fp == 0, spec = NaN; end
    mv(j:j+4) = [sens prec f1 spec auroc(sum(Pk(:, S), 2), ismember(iT, S))]; F1(d) = f1; j = j + 5;
end
present = arrayfun(@(d) any(iT == d), 1:K);
mv(4) = mean(F1(present), 'omitnan');
pn = ismember(iP, [3 4]);
mv(35:39) = [sum(pn & iT == 1), sum(pn & iT == 2), sum(pn & iT == 5), sum(pn), sum(ismember(iT, [3 4]))];
end
