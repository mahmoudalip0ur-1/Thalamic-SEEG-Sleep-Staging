%% S05_Channel_Level_Model.m
% =========================================================================
% Step 5 of 10 - Channel-level random-forest outputs
%
% WHAT IT DOES
%   Channel-level random-forest posteriors for the single-channel, electrode and subset analyses.
%   The intracranial model is retrained with the training rows and settings of S03; the output
%   is compared with the stored all-intracranial posteriors (random_forest_retraining_check.csv).
%
% MANUSCRIPT  Methods 2.5
% INPUT       results/features (S02), results/random_forest (S03)
% OUTPUT      results/channel_posteriors; random_forest_retraining_check.csv
% =========================================================================

C = config_study();
channel_posteriors(C);

%% ========================================================================

function channel_posteriors(C)
REC = load_recordings(C);
Q = load(fullfile(C.RF_DIR, 'training_pool.mat'), 'POOL');
assert(numel(Q.POOL) == numel(REC), 'training_pool.mat does not match the index files; rerun S03.');
need = arrayfun(@(r) ~isfile(recording_file(C.CHAN_DIR, r, 'channels')), REC) | C.FORCE;
CHK = {};
for i = 1:max([REC.ParticipantIdx])
    te = find([REC.ParticipantIdx] == i); tr = find([REC.ParticipantIdx] ~= i);
    if ~any(need(te)), continue; end
    [X, y] = pool_rows(Q.POOL, tr, 'iEEG');
    pick = balanced_rows(y, C.STAGE_CODES, C.MAX_TRAIN_ROWS, C.RNG_SEED + i);
    mdl = train_rf(X(pick, :), y(pick), C); clear X y
    L = load(fullfile(C.RF_DIR, sprintf('fold_sub-%s.mat', REC(te(1)).Participant)), 'R', 'Prior', 'A');
    for s = te
        D = load_features(REC(s), C);
        ChanPost = predict_channels(mdl, D, 'iEEG'); ChanIdx = find(D.Mask.iEEG);
        Prior = L.Prior; A = L.A;
        save(recording_file(C.CHAN_DIR, REC(s), 'channels'), 'ChanPost', 'ChanIdx', 'Prior', 'A', '-v7.3');
        r = find(strcmp({L.R.Recording}, REC(s).Recording) & strcmp({L.R.Group}, 'iEEG'), 1);
        ref = double(L.R(r).UnitPost(:, :, strcmp(L.R(r).UnitNames, 'iEEG_All')));
        new = reshape(double(mean(ChanPost, 2)), D.nEp, []);
        cc = corr(ref, new);
        CHK(end+1, :) = {string(REC(s).Participant), string(REC(s).Recording), max(abs(ref - new), [], 'all'), mean(diag(cc))}; %#ok<AGROW>
        fprintf('  sub-%s rec-%s: %d channels, correlation with S03 = %.4f\n', REC(s).Participant, REC(s).Recording, numel(ChanIdx), CHK{end, 4});
    end
end
if ~isempty(CHK)
    writetable(cell2table(CHK, 'VariableNames', {'Participant','Recording','MaxAbsDiff','MeanCorrelation'}), ...
        fullfile(C.TAB_DIR, 'random_forest_retraining_check.csv'));
end
end
