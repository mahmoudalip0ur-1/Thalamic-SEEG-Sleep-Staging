function q = fdr_bh(p)
% FDR_BH Benjamini-Hochberg adjusted p values (NaN entries are ignored).
q = nan(size(p)); ok = isfinite(p); pv = p(ok); n = numel(pv); if n == 0, return; end
[ps, o] = sort(pv(:)); qs = min(1, flipud(cummin(flipud(ps .* n ./ (1:n)'))));
t = zeros(n, 1); t(o) = qs; q(ok) = t;
end
