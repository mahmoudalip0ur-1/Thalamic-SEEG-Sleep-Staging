function S = block_stats(xe, keep, B, nBlk, C, F)
% BLOCK_STATS Sufficient statistics per 2-s block of one filtered segment.
% xe: segment with overlap on both sides, keep: samples of the segment proper. Derivatives, zero
% crossings and ordinal patterns use the neighboring samples, so segment edges are exact.
Xb = reshape(xe(keep), B, nBlk);
S.BB = broadband_stats(xe, keep, B, nBlk);
P = abs(fft(Xb .* F.hann, [], 1)).^2; S.PSD = P(F.psdBins, :);
S.LZC = lz_complexity(Xb > median(Xb, 1)) * log2(B) / B;
S.HFD = hfd_blocks(Xb, C.HFD_KMAX);
nB = size(C.BANDS, 1);
S.BandP = zeros(nB, nBlk); S.BandSd2 = zeros(nB, nBlk); S.BandSdd2 = zeros(nB, nBlk);
S.BandPE = zeros(6*nB, nBlk);
for b = 1:nB
    xb = zerophase(F.sosBand{b}, xe, F.padN);
    [S.BandP(b,:), S.BandSd2(b,:), S.BandSdd2(b,:), S.BandPE((b-1)*6 + (1:6), :)] = band_stats(xb, keep, B, nBlk);
end
end

function M = broadband_stats(xe, keep, B, nBlk)
Xb = reshape(xe(keep), B, nBlk); X2 = Xb.^2;
M.S1 = sum(Xb, 1);        M.S2 = sum(X2, 1);
M.S3 = sum(X2 .* Xb, 1);  M.S4 = sum(X2.^2, 1);
d1e = [0; diff(xe)];      D1 = reshape(d1e(keep), B, nBlk);
M.Sd2 = sum(D1.^2, 1);    M.Sabs = sum(abs(D1), 1);
d2e = [0; diff(d1e)];     M.Sdd2 = sum(reshape(d2e(keep), B, nBlk).^2, 1);
zce = [false; (xe(1:end-1) .* xe(2:end)) < 0];
M.Szc = sum(reshape(zce(keep), B, nBlk), 1);
M.PE = ordinal_counts(xe, keep, B, nBlk);
end

function [S2, Sd2, Sdd2, PE] = band_stats(xe, keep, B, nBlk)
S2 = sum(reshape(xe(keep), B, nBlk).^2, 1);
d1e = [0; diff(xe)];  Sd2  = sum(reshape(d1e(keep), B, nBlk).^2, 1);
d2e = [0; diff(d1e)]; Sdd2 = sum(reshape(d2e(keep), B, nBlk).^2, 1);
PE = ordinal_counts(xe, keep, B, nBlk);
end
