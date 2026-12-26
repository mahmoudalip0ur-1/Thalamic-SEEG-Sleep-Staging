%% S10_SleepSEEG_Normalization_Windows.m
% =========================================================================
% Step 10 of 10 - SleepSEEG with alternative normalization windows
%
% WHAT IT DOES
%   Sensitivity of SleepSEEG to its feature-normalization window (Supplementary Methods S2).
%     Night : nocturnal sleep period (main analysis)
%     Clock : 22:00-07:00, derived from the recording start time; no use of the expert scoring
%     Whole : every epoch
%   Clock falls back to Whole when less than 2 h of the recording lies inside the clock window or when
%   the start time is unknown.
%
% MANUSCRIPT  Supplementary Methods S2
% INPUT       results/features (S02), functions/SleepSEEG_models.mat
% OUTPUT      sleepseeg_normalization_recordings.csv, sleepseeg_normalization_summary.csv
% =========================================================================

C = config_study();
normalization_windows(C);

%% ========================================================================

function normalization_windows(C)
CLOCK_H = [22 7]; MIN_H = 2; UNITS = ["Thalamus","MesialTemporal","TemporalNeocortex","WhiteMatter","iEEG_All"];
REC = load_recordings(C); M = {}; V = {};
for s = 1:numel(REC)
    rec = REC(s); idx = find(rec.Channels.Modality == "iEEG"); CH = rec.Channels(idx, :);
    F = load(recording_file(C.FEAT_DIR, rec, 'features'), 'EpochSS');
    X = permute(double(F.EpochSS(:, :, idx)), [3 1 2]);
    for mode = ["Night","Clock","Whole"]
        normWin = true(rec.nEp, 1); used = "Whole";
        if mode == "Night", normWin = rec.Night; used = "Night";
        elseif mode == "Clock" && isfinite(rec.StartClockSec)
            h = mod(rec.StartClockSec + (0:rec.nEp-1)' * C.EPOCH_SEC, 86400) / 3600;
            inClock = h >= CLOCK_H(1) | h < CLOCK_H(2);
            if sum(inClock) * C.EPOCH_SEC / 3600 >= MIN_H, normWin = inClock; used = "Clock"; end
        end
        PP = permute(sleepseeg_score(X, normWin, C.SLEEPSEEG_VERSION, C.MODEL_DIR), [2 1 3]);
        for u = UNITS
            if u == "iEEG_All", ix = 1:height(CH); else, ix = find(CH.System == u); end
            if isempty(ix), continue; end
            [pred, P5] = sleepseeg_combine(PP(:, ix, :), C);
            MV = evaluate_windows(rec, pred, P5, C);
            for w = 1:numel(C.WINDOWS)
                M(end+1, :) = {string(rec.Participant), string(rec.Recording), mode, used, C.WINDOWS(w), u}; %#ok<AGROW>
                V{end+1, 1} = MV(w, :); %#ok<AGROW>
            end
        end
    end
    fprintf('  sub-%s rec-%s\n', rec.Participant, rec.Recording);
end
T = [cell2table(M, 'VariableNames', {'Participant','Recording','Normalization','WindowUsed','Window','Unit'}), ...
     array2table(vertcat(V{:}), 'VariableNames', cellstr(C.METRICS))];
writetable(T, fullfile(C.TAB_DIR, 'sleepseeg_normalization_recordings.csv'));
VARS = {'DetNREM_AUC','DetNREM_F1','Kappa'};
P = groupsummary(T, {'Participant','Normalization','Window','Unit'}, 'mean', VARS);
S = groupsummary(P, {'Window','Unit','Normalization'}, 'mean', strcat('mean_', VARS));
S.Properties.VariableNames = regexprep(S.Properties.VariableNames, '^mean_mean_', '');
S = renamevars(S, 'GroupCount', 'nParticipants');
writetable(S, fullfile(C.TAB_DIR, 'sleepseeg_normalization_summary.csv'));
disp(S);
end
