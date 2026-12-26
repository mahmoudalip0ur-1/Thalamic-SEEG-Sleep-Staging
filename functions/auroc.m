function a = auroc(s, l)
% AUROC Area under the ROC curve from ranks (ties averaged). s: scores, l: logical labels.
s = s(:); l = logical(l(:)); k = isfinite(s); s = s(k); l = l(k);
n1 = sum(l); n0 = sum(~l);
if n1 == 0 || n0 == 0, a = NaN; return; end
r = tiedrank(s); a = (sum(r(l)) - n1 * (n1 + 1) / 2) / (n1 * n0);
end
