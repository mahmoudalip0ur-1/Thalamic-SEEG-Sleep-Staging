function k = kappa_labels(yT, yP, C)
% KAPPA_LABELS Five-stage Cohen's kappa of two label sequences (NaN = excluded epoch).
ok = isfinite(yT) & isfinite(yP);
[~, a] = ismember(yT(ok), C.STAGE_CODES); [~, b] = ismember(yP(ok), C.STAGE_CODES);
CM = accumarray([a b], 1, [5 5]); N = sum(CM(:)); if N == 0, k = NaN; return; end
po = trace(CM) / N; pe = sum(sum(CM, 2) .* sum(CM, 1)') / N^2; k = (po - pe) / (1 - pe);
end
