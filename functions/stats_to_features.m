function Fm = stats_to_features(A, n, nb, C, F)
% STATS_TO_FEATURES Epoch statistics to the 56 base features (order as FEATURE_NAMES).
B = A.BB;
mu = B.S1/n; ex2 = B.S2/n; ex3 = B.S3/n; ex4 = B.S4/n;
v  = ex2 - mu.^2; v(v <= 0) = NaN;
m3 = ex3 - 3*mu.*ex2 + 2*mu.^3;
m4 = ex4 - 4*mu.*ex3 + 6*mu.^2.*ex2 - 3*mu.^4;
vd = B.Sd2/n; vdd = B.Sdd2/n;
mob  = sqrt(vd ./ v);
comp = sqrt(vdd ./ vd) ./ mob;
pe   = B.PE ./ sum(B.PE, 1);
PEbb = -sum(pe .* log(pe + (pe == 0)), 1) / log(6);
BBf = [log10(v); mob; comp; m3 ./ v.^1.5; m4 ./ v.^2; log10(B.Sabs/n); B.Szc/n*C.FS; PEbb; A.LZC/nb; A.HFD/nb];
% ---- spectral ----
P  = A.PSD / nb;
Pk = max(P(F.keep, :), realmin); fk = F.psdF(F.keep);
pn = Pk ./ sum(Pk, 1);
SpecEnt = -sum(pn .* log(pn), 1) / log(numel(fk));
[~, iSEF] = max(cumsum(pn, 1) >= 0.95, [], 1);
SEF  = fk(iSEF)';
Cent = fk' * pn;
s1 = fk >= C.APER_FIT_HZ(1) & fk <= C.APER_FIT_HZ(2);
b1 = [ones(sum(s1),1) log10(fk(s1))] \ log10(Pk(s1, :));
s2 = fk >= C.SLOPE_HI_HZ(1) & fk <= C.SLOPE_HI_HZ(2);
b2 = [ones(sum(s2),1) log10(fk(s2))] \ log10(Pk(s2, :));
bp = A.BandP / n;
logBP = log10(max(bp, realmin));
relBP = bp ./ sum(bp, 1);
SPf = [logBP; relBP; SpecEnt; SEF; Cent; -b1(2,:); b1(1,:); b2(2,:)];
% ---- per-band complexity ----
nB = size(C.BANDS, 1);
mobB  = sqrt((A.BandSd2/n) ./ bp);
compB = sqrt((A.BandSdd2/n) ./ (A.BandSd2/n)) ./ mobB;
cnt = reshape(A.BandPE, 6, nB, []);
pb  = cnt ./ sum(cnt, 1);
PEB = reshape(-sum(pb .* log(pb + (pb == 0)), 1) / log(6), nB, []);
Fm = [BBf; SPf; mobB; compB; PEB];
Fm(~isfinite(Fm)) = NaN;
end
