%% S04_SleepSEEG_Scoring.m
% =========================================================================
% Step 4 of 10 - Pretrained SleepSEEG classifier
%
% WHAT IT DOES
%   Pretrained SleepSEEG applied to every intracranial channel, without retraining.
%   Its features (S02) come from the same 256-Hz bipolar signals and expert-aligned epochs as the
%   random forest and are normalized over the nocturnal sleep period.
%
% MANUSCRIPT  Methods 2.4; Supplementary Methods S2
% INPUT       results/features (S02), functions/SleepSEEG_models.mat
% OUTPUT      results/sleepseeg
% =========================================================================

C = config_study();
score_sleepseeg(C);

%% ========================================================================

function score_sleepseeg(C)
assert(isfile(fullfile(C.MODEL_DIR, 'SleepSEEG_models.mat')), ...
    'SleepSEEG_models.mat not found in %s. Download it from doi:10.5281/zenodo.15065944.', C.MODEL_DIR);
REC = load_recordings(C);
for k = 1:numel(REC)
    outFile = recording_file(C.SS_DIR, REC(k), 'sleepseeg');
    if isfile(outFile) && ~C.FORCE, continue; end
    F = load(recording_file(C.FEAT_DIR, REC(k), 'features'), 'EpochSS', 'VarName');
    assert(isequal(string(F.VarName), string(REC(k).Channels.VarName)), 'Channel order differs between index and features.');
    ChanIdx = find(REC(k).Channels.Modality == "iEEG");
    post = sleepseeg_score(permute(double(F.EpochSS(:, :, ChanIdx)), [3 1 2]), REC(k).Night, C.SLEEPSEEG_VERSION, C.MODEL_DIR);
    PP = single(permute(post, [2 1 3]));                       % epochs x channels x 7
    save(outFile, 'PP', 'ChanIdx', '-v7.3');
    fprintf('  sub-%s rec-%s: %d channels\n', REC(k).Participant, REC(k).Recording, numel(ChanIdx));
end
end
