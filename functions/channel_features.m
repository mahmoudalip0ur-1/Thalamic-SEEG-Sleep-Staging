function [EpF, EpSS] = channel_features(x, nEp, C, F)
% CHANNEL_FEATURES Base and SleepSEEG features of one channel (whole recording).
% Filtering and block statistics run in 1-h segments with 60-s overlaps that are trimmed.
L = C.EPOCH_SEC * C.FS; nS = nEp * L;
x = x(:); x(~isfinite(x)) = 0;
if numel(x) < nS, x(end+1:nS) = 0; end
x = x(1:nS);
B = C.BLOCK_N; nBlk = nEp * C.EP_BLOCKS; nB = size(C.BANDS, 1);

% ---- SleepSEEG features: unfiltered signal, 32-s window centered on the epoch ----
EpSS = nan(nEp, 24, 'single');
st0 = (0:nEp-1)' * L - C.FS + 1;
okE = find(st0 >= 1 & st0 + 8191 <= nS);
for b0 = 1:400:numel(okE)
    e = okE(b0:min(b0 + 399, numel(okE)));
    W = double(x(st0(e)' + (0:8191)'));
    W = W - mean(W, 1);
    EpSS(e, :) = single(sleepseeg_features(W))';
end

% ---- base features: sufficient statistics per 2-s block, summed to epochs ----
BS.PSD = zeros(numel(F.psdBins), nBlk); BS.LZC = zeros(1, nBlk); BS.HFD = zeros(1, nBlk);
BS.BandP = zeros(nB, nBlk); BS.BandSd2 = zeros(nB, nBlk); BS.BandSdd2 = zeros(nB, nBlk); BS.BandPE = zeros(6*nB, nBlk);
bbF = {'S1','S2','S3','S4','Sd2','Sabs','Sdd2','Szc'};
for i = 1:numel(bbF), BS.BB.(bbF{i}) = zeros(1, nBlk); end
BS.BB.PE = zeros(6, nBlk);
ov = C.SEG_OVL_SEC * C.FS;
for e1 = 1:C.SEG_EPOCHS:nEp
    e2 = min(e1 + C.SEG_EPOCHS - 1, nEp);
    a = (e1 - 1) * L + 1; b = e2 * L;
    ea = max(1, a - ov); eb = min(nS, b + ov);
    keep = (a - ea + 1):(b - ea + 1);
    xe = zerophase(F.sosBS, zerophase(F.sosHP, double(x(ea:eb)), F.padN), F.padN);
    cols = (e1 - 1) * C.EP_BLOCKS + 1 : e2 * C.EP_BLOCKS;
    Sg = block_stats(xe, keep, B, numel(cols), C, F);
    BS.PSD(:, cols) = Sg.PSD; BS.LZC(cols) = Sg.LZC; BS.HFD(cols) = Sg.HFD;
    BS.BandP(:, cols) = Sg.BandP; BS.BandSd2(:, cols) = Sg.BandSd2; BS.BandSdd2(:, cols) = Sg.BandSdd2;
    BS.BandPE(:, cols) = Sg.BandPE;
    for i = 1:numel(bbF), BS.BB.(bbF{i})(cols) = Sg.BB.(bbF{i}); end
    BS.BB.PE(:, cols) = Sg.BB.PE;
end
EpF = single(stats_to_features(agg_epochs(BS, C, nEp), C.EP_BLOCKS*B, C.EP_BLOCKS, C, F))';
end
