%% S07_Statistics_and_Tables.m
% =========================================================================
% Step 7 of 10 - Summaries, paired comparisons and predictor importance
%
% WHAT IT DOES
%   Participant-level summaries, paired comparisons and random-forest predictor importance.
%   The participant is the unit of inference: recordings are averaged within participants, summaries are
%   means with bootstrap 95% CIs, and p values come from recording-level mixed models with a random
%   intercept per participant. Benjamini-Hochberg correction is applied within each comparison family,
%   analysis window and metric.
%
% MANUSCRIPT  Methods 2.6; Table 1; Supplementary Tables S3-S6, S8-S10
% INPUT       results/evaluation (S06), results/random_forest (S03)
% OUTPUT      CSV files in results/tables
% =========================================================================

C = config_study();
compute_statistics(C);

%% ========================================================================

function compute_statistics(C)
E = load(fullfile(C.EVAL_DIR, 'evaluation.mat'), 'UNITS', 'THRESH', 'CHANNELS', 'SUBSETS');
MET = E.UNITS;
MET.FracFalseNREM_W   = MET.FalseNREM_W   ./ MET.PredNREM_n;
MET.FracFalseNREM_N1  = MET.FalseNREM_N1  ./ MET.PredNREM_n;
MET.FracFalseNREM_REM = MET.FalseNREM_REM ./ MET.PredNREM_n;
FALSE_COLS = {'FracFalseNREM_W','FracFalseNREM_N1','FracFalseNREM_REM'};

%% ---- participant means and summary (Table 1, Tables S4-S5) ----
KEYS = {'Participant','Window','Classifier','Unit','UnitClass','SOZExcluded'};
SUB = average(MET, KEYS, [cellstr(C.METRICS(2:34)), FALSE_COLS]);
rs = RandStream('mt19937ar', 'Seed', C.RNG_SEED);
[G, SUM] = findgroups(SUB(:, KEYS(2:end)));
SUM.nParticipants = splitapply(@(x) sum(isfinite(x)), SUB.Kappa, G);
for m = [{'Kappa','Acc','MacroF1'}, strcat('Det', C.DET, '_F1'), ...
         {'DetNREM_Sens','DetNREM_Prec','DetNREM_Spec','DetNREM_AUC','DetREM_AUC'}, FALSE_COLS]
    SUM.([m{1} '_Mean']) = splitapply(@(x) mean(x, 'omitnan'), SUB.(m{1}), G);
    ci = nan(height(SUM), 2);
    for k = 1:height(SUM), ci(k, :) = boot_ci(SUB.(m{1})(G == k), C.N_BOOT, rs); end
    SUM.([m{1} '_CIlo']) = ci(:, 1); SUM.([m{1} '_CIhi']) = ci(:, 2);
end
writetable(SUB, fullfile(C.TAB_DIR, 'participant_unit_metrics.csv'));
writetable(SUM, fullfile(C.TAB_DIR, 'unit_summary.csv'));

%% ---- N2+N3 detection at fixed probability thresholds ----
TH = average(E.THRESH, {'Participant','Window','Classifier','Unit','Tau'}, {'Coverage','Precision','FracFlag_W','FracFlag_N1','FracFlag_REM'});
writetable(average(TH, {'Window','Classifier','Unit','Tau'}, {'Coverage','Precision','FracFlag_W','FracFlag_N1','FracFlag_REM'}), ...
    fullfile(C.TAB_DIR, 'n2n3_thresholds.csv'));

%% ---- paired comparisons (Tables S3, S6, S8-S10) ----
RF = "RF+HMM"; SS = "SleepSEEG";
units = @(cls, classes) testable_units(SUB, cls, classes, C);
ANAT = ["Modality","System","Structure","ThalFamily"];
BOTH = intersect(units(RF, ANAT), units(SS, ANAT), 'stable');                  % scored by both classifiers
SYS  = units(RF, "System");
STRU = setdiff(units(RF, ["Structure","ThalFamily"]), "White matter", 'stable');
FUS  = units(RF, "Fusion");
MOD  = intersect(["iEEG_All","iEEG_GM"], units(RF, "Modality"), 'stable');
REFS = ["Scalp","iEEG_All","MesialTemporal","TemporalNeocortex","Hippocampus","White matter"];
POOL = ["iEEG_All","White matter","MesialTemporal","TemporalNeocortex"] + "@kThal";
SOZU = [MOD, SYS, STRU];
SOZU = SOZU(arrayfun(@(u) count_participants(SUB, RF, u + "|nonSOZ", "Whole") >= C.MIN_PARTICIPANTS, SOZU));
ST = {};
for w = C.WINDOWS
    for m = C.STAT_METRICS
        for u = BOTH,                              add(RF, u, SS, u, "RF_vs_SleepSEEG"); end
        for u = [MOD, SYS, "White matter", FUS],   add(RF, u, RF, "Scalp", "Unit_vs_Scalp"); end
        for c = [RF, SS]
            for u = [SYS, STRU],                   add(c, u, c, "White matter", "Region_vs_WhiteMatter_" + c); end
            for u = REFS
                if c == RF || u ~= "Scalp",        add(c, "Thalamus", c, u, "Thalamus_vs_Unit_" + c); end
            end
            for u = POOL,                          add(c, "Thalamus@kThal", c, u, "Thalamus_vs_MatchedSubsets_" + c); end
            for u = SOZU,                          add(c, u + "|nonSOZ", c, u, "SOZ_Removed_" + c); end
            add(c, "Thalamus", c, "MesialTemporal|nonSOZ", "Thalamus_vs_nonSOZ_MesialTemporal_" + c);
        end
    end
end
STAT = vertcat(ST{:}); STAT = STAT(STAT.nParticipants > 0, :);
STAT.q_FDR = nan(height(STAT), 1);
g = findgroups(STAT.Family, STAT.Window, STAT.Metric);
for k = 1:max(g), STAT.q_FDR(g == k) = fdr_bh(STAT.p_LME(g == k)); end
writetable(STAT, fullfile(C.TAB_DIR, 'paired_comparisons.csv'));

%% ---- single channels, thalamic electrodes and channel subsets (Figures 3 and S6) ----
KEY = {'Kappa','MacroF1','DetNREM_AUC','DetNREM_F1','DetNREM_Sens','DetNREM_Prec'};
CHN = E.CHANNELS;
CHAN = average(CHN(CHN.Level == "Channel", :), {'Participant','Window','Classifier','System','Structure'}, KEY);
ELEC = average(CHN(CHN.Level == "ThalamicElectrode", :), {'Participant','Window','Classifier','Electrode','Hemisphere','Nucleus','nChannels'}, KEY);
SUBS = average(E.SUBSETS, {'Participant','Window','Classifier','Pool','k','IsKThal'}, KEY);
writetable(CHAN, fullfile(C.TAB_DIR, 'single_channel_metrics.csv'));
writetable(ELEC, fullfile(C.TAB_DIR, 'thalamic_electrode_metrics.csv'));
writetable(SUBS, fullfile(C.TAB_DIR, 'channel_subset_metrics.csv'));

%% ---- predictor importance, normalized per fold (Figure S5) ----
folds = dir(fullfile(C.RF_DIR, 'fold_sub-*.mat')); IMP = {};
for grp = ["Scalp","iEEG"]
    imp = []; names = {};
    for f = 1:numel(folds)
        L = load(fullfile(C.RF_DIR, folds(f).name), 'Importance', 'FEAT_NAMES', 'IND_NAMES');
        if ~isfield(L.Importance, grp), continue; end
        v = L.Importance.(grp)(:)'; imp = [imp; v / sum(v)]; %#ok<AGROW>
        names = string([L.FEAT_NAMES, L.IND_NAMES.(grp)])';
    end
    if isempty(imp), continue; end
    T = table(repmat(grp, numel(names), 1), names, extractBefore(names, "_"), mean(imp, 1)', std(imp, 0, 1)', ...
        'VariableNames', {'Model','Feature','Family','MeanImportance','SDImportance'});
    IMP{end+1} = sortrows(T, 'MeanImportance', 'descend'); %#ok<AGROW>
end
IMP = vertcat(IMP{:});
writetable(IMP, fullfile(C.TAB_DIR, 'predictor_importance.csv'));
save(fullfile(C.EVAL_DIR, 'statistics.mat'), 'SUB', 'SUM', 'STAT', 'CHAN', 'ELEC', 'SUBS', 'IMP', '-v7.3');
fprintf('  %d paired comparisons\n', height(STAT));

    function add(cA, uA, cB, uB, family)
        ST{end+1} = paired_comparison(MET, cA, uA, cB, uB, family, m, w, [], C, rs);
    end
end

%% ------------------------------------------------------------------------
function S = average(T, keys, vars)
S = groupsummary(T, keys, 'mean', vars);
S.Properties.VariableNames = regexprep(S.Properties.VariableNames, '^mean_', '');
S = renamevars(S, 'GroupCount', 'nAveraged');
end
