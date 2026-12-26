function F = design_filters(C)
% DESIGN_FILTERS Filters (second-order sections) and spectral constants used by CHANNEL_FEATURES.
[z,p,k] = butter(2, C.HP_HZ/(C.FS/2), 'high');      F.sosHP = zp2sos(z,p,k);
[z,p,k] = butter(2, C.NOTCH_HZ/(C.FS/2), 'stop');   F.sosBS = zp2sos(z,p,k);
F.sosBand = cell(size(C.BANDS,1), 1);
for b = 1:size(C.BANDS,1)
    [z,p,k] = butter(C.BAND_FILT_ORDER, C.BANDS(b,:)/(C.FS/2), 'bandpass'); F.sosBand{b} = zp2sos(z,p,k);
end
F.hann = hann(C.BLOCK_N, 'periodic');
fAll = (0:C.BLOCK_N-1)' * C.FS / C.BLOCK_N;
F.psdBins = find(fAll >= 0.5 & fAll <= C.PSD_FMAX);
F.psdF = fAll(F.psdBins);
F.keep = ~(F.psdF >= C.NOTCH_HZ(1) & F.psdF <= C.NOTCH_HZ(2));
F.padN = C.PAD_SEC * C.FS;
end
