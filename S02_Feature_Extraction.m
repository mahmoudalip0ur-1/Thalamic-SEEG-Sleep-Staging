%% S02_Feature_Extraction.m
% =========================================================================
% Step 2 of 10 - Features of every channel and 30-s epoch
%
% WHAT IT DOES
%   Features of every channel and 30-s epoch.
%     EpochFeat [epochs x 56 x channels]  broadband (10), spectral (22) and band-specific (24) features
%     EpochSS   [epochs x 24 x channels]  SleepSEEG wavelet and multifractal features
%   The 28 band-power ratios are derived from the log band powers when the features are loaded.
%   Signals are filtered with zero phase, so this step is offline by design.
%
% MANUSCRIPT  Methods 2.4; Supplementary Methods S1
% INPUT       data/index, data/bipolar_256Hz
% OUTPUT      results/features
% =========================================================================

C = config_study();
extract_features(C);

%% ========================================================================

function extract_features(C)
F = design_filters(C);
[FeatNames, SSNames] = feature_names(C);
REC = load_recordings(C);
nWorkers = 0; if C.USE_PARALLEL, nWorkers = Inf; end
for k = 1:numel(REC)
    outFile = recording_file(C.FEAT_DIR, REC(k), 'features');
    if isfile(outFile) && ~C.FORCE, continue; end
    sigFile = recording_file(C.SIGNAL_DIR, REC(k), 'bipolar');
    assert(isfile(sigFile), 'Signal file missing: %s', sigFile);
    vn = cellstr(REC(k).Channels.VarName); nCh = numel(vn); nEp = REC(k).nEp;
    Ep = cell(nCh, 1); Es = cell(nCh, 1); t = tic;
    parfor (c = 1:nCh, nWorkers)
        X = load(sigFile, vn{c});
        [Ep{c}, Es{c}] = channel_features(X.(vn{c}), nEp, C, F);
    end
    EpochFeat = cat(3, Ep{:}); EpochSS = cat(3, Es{:}); VarName = REC(k).Channels.VarName;
    save(outFile, 'EpochFeat', 'EpochSS', 'FeatNames', 'SSNames', 'VarName', '-v7.3');
    fprintf('  sub-%s rec-%s: %d channels (%.1f min)\n', REC(k).Participant, REC(k).Recording, nCh, toc(t) / 60);
end
end
