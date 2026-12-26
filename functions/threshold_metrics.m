function th = threshold_metrics(yTrue, P, C)
% THRESHOLD_METRICS N2+N3 detection at fixed probability thresholds C.TAU.
% Columns: tau, nFlagged, nTrue, TP, coverage, precision, fraction of flagged epochs scored W / N1 / REM.
ok = isfinite(yTrue) & all(isfinite(P), 2);
s = P(ok, 3) + P(ok, 4); y = yTrue(ok); tn = ismember(y, [2 3]); nT = sum(tn);
th = nan(numel(C.TAU), 9);
for t = 1:numel(C.TAU)
    f = s >= C.TAU(t); nf = sum(f); tp = sum(f & tn);
    cov = tp / nT; if nT == 0, cov = NaN; end
    if nf == 0, pr = NaN; fw = NaN; f1 = NaN; fr = NaN; else, pr = tp / nf; fw = sum(f & y == 0) / nf; f1 = sum(f & y == 1) / nf; fr = sum(f & y == 4) / nf; end
    th(t, :) = [C.TAU(t) nf nT tp cov pr fw f1 fr];
end
end
