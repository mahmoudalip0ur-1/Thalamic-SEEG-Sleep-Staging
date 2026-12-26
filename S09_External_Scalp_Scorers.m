%% S09_External_Scalp_Scorers.m
% =========================================================================
% Step 9 of 10 - Pretrained scalp-EEG scorers (SLEEPYLAND)
%
% WHAT IT DOES
%   Pretrained scalp-EEG sleep scorers (SLEEPYLAND) compared with RF + HMM on scalp (Table S7, Figure S4).
%   Input: <data>/sleepyland/sub-<ID>_rec-<ID>/<model>/majority/ with the *_PRED.npy (epochs x 5
%   probabilities, W N1 N2 N3 REM) and *_PRED.annot files written by SLEEPYLAND. Requires readNPY.m.
%   Labels are the majority vote across channels. Benjamini-Hochberg correction covers all rows compared
%   with the reference (the scorers in MODELS, RF + HMM on the thalamus and SleepSEEG on all
%   intracranial channels) within each window and metric.
%
% MANUSCRIPT  Methods 2.4; Supplementary Methods S3; Supplementary Table S7; Supplementary Figure S4
% INPUT       data/sleepyland, functions/readNPY.m, results/evaluation (S06)
% OUTPUT      scalp_scorers_summary.csv, scalp_scorers_comparisons.csv, figure
% =========================================================================

C = config_study();
compare_scalp_scorers(C);

%% ========================================================================

function compare_scalp_scorers(C)
MODELS = ["usleep","yasa","deepresnet","transformer","ensemble"];
LABELS = ["U-Sleep","YASA","DeepResNet","SleepTransformer","SLEEPYLAND ensemble"];
assert(exist('readNPY', 'file') == 2, 'readNPY.m not found in %s (see README).', C.MODEL_DIR);
REC = load_recordings(C); M = {}; V = {};
for s = 1:numel(REC)
    for k = 1:numel(MODELS)
        folder = fullfile(C.SCORER_DIR, sprintf('sub-%s_rec-%s', REC(s).Participant, REC(s).Recording), char(MODELS(k)), 'majority');
        if ~isfolder(folder), fprintf('  missing: %s\n', folder); continue; end
        [pred, P, hasP] = load_scalp_scorer(folder, REC(s).nEp, C);
        if isempty(pred), continue; end
        MV = evaluate_windows(REC(s), pred, P, C);
        if ~hasP, MV(:, contains(C.METRICS, "_AUC")) = NaN; end
        for w = 1:numel(C.WINDOWS)
            M(end+1, :) = {string(REC(s).Participant), string(REC(s).Recording), C.WINDOWS(w), LABELS(k), "Scalp"}; %#ok<AGROW>
            V{end+1, 1} = MV(w, :); %#ok<AGROW>
        end
    end
end
assert(~isempty(M), 'No SLEEPYLAND output found in %s.', C.SCORER_DIR);
KEYS = {'Participant','Recording','Window','Classifier','Unit'};
EXT = [cell2table(M, 'VariableNames', KEYS), array2table(vertcat(V{:}), 'VariableNames', cellstr(C.METRICS))];

E = load(fullfile(C.EVAL_DIR, 'evaluation.mat'), 'UNITS');
own = (E.UNITS.Classifier == "RF+HMM" & ismember(E.UNITS.Unit, ["Scalp","Thalamus"])) | ...
      (E.UNITS.Classifier == "SleepSEEG" & E.UNITS.Unit == "iEEG_All");
own = own & ismember(E.UNITS.Participant + "|" + E.UNITS.Recording, EXT.Participant + "|" + EXT.Recording);
ALL = [E.UNITS(own, [KEYS, cellstr(C.METRICS)]); EXT];

%% ---- participant means, summary and paired comparisons ----
SUB = groupsummary(ALL, {'Participant','Window','Classifier','Unit'}, 'mean', cellstr(C.METRICS(2:34)));
SUB.Properties.VariableNames = regexprep(SUB.Properties.VariableNames, '^mean_', '');
rs = RandStream('mt19937ar', 'Seed', C.RNG_SEED);
[G, SUM] = findgroups(SUB(:, {'Window','Classifier','Unit'}));
SUM.nParticipants = splitapply(@numel, SUB.Kappa, G);
for m = ["Kappa","DetNREM_AUC","DetNREM_F1","DetNREM_Sens","DetNREM_Prec"]
    SUM.(m + "_Mean") = splitapply(@(x) mean(x, 'omitnan'), SUB.(m), G);
    ci = nan(height(SUM), 2); for g = 1:height(SUM), ci(g, :) = boot_ci(SUB.(m)(G == g), C.N_BOOT, rs); end
    SUM.(m + "_CIlo") = ci(:, 1); SUM.(m + "_CIhi") = ci(:, 2);
end
writetable(SUM, fullfile(C.TAB_DIR, 'scalp_scorers_summary.csv'));

rows = unique(ALL(:, {'Classifier','Unit'}), 'rows');
rows = rows(~(rows.Classifier == "RF+HMM" & rows.Unit == "Scalp"), :); ST = {};
for w = C.WINDOWS, for m = C.STAT_METRICS, for r = 1:height(rows) %#ok<ALIGN>
    ST{end+1} = paired_comparison(ALL, rows.Classifier(r), rows.Unit(r), "RF+HMM", "Scalp", "Scorer_vs_RF+HMM_Scalp", m, w, [], C, rs); %#ok<AGROW>
end, end, end
STAT = vertcat(ST{:}); STAT.q_FDR = nan(height(STAT), 1);
g = findgroups(STAT.Window, STAT.Metric);
for k = 1:max(g), STAT.q_FDR(g == k) = fdr_bh(STAT.p_LME(g == k)); end
writetable(STAT, fullfile(C.TAB_DIR, 'scalp_scorers_comparisons.csv'));

%% ---- figure ----
P = {'Kappa','Five-stage kappa',[0 1]; 'DetNREM_AUC','N2+N3 AUC',[0.5 1]; 'DetNREM_F1','N2+N3 F1',[0 1]};
cls = ["RF+HMM", LABELS, "RF+HMM"]; unit = ["Scalp", repmat("Scalp", 1, numel(LABELS)), "Thalamus"];
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 9]); tl = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact');
for p = 1:3, for w = C.WINDOWS %#ok<ALIGN>
    ax = nexttile(tl); hold(ax, 'on');
    for k = 1:numel(cls)
        v = SUB.(P{p, 1})(SUB.Classifier == cls(k) & SUB.Unit == unit(k) & SUB.Window == w); v = v(isfinite(v));
        if isempty(v), continue; end
        col = [0.45 0.45 0.45]; if k == 1, col = C.COL.RF; elseif k == numel(cls), col = [0 0 0]; end
        scatter(ax, k + 0.06 * randn(rs, numel(v), 1), v, 14, col, 'filled', 'MarkerFaceAlpha', 0.4);
        plot(ax, [k k], boot_ci(v, C.N_BOOT, rs), '-', 'Color', col, 'LineWidth', 1.5);
        plot(ax, k, mean(v), 'o', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
    end
    set(ax, 'XTick', 1:numel(cls), 'XTickLabel', ["RF + HMM, scalp", LABELS, "RF + HMM, thalamus"], 'XTickLabelRotation', 35, ...
        'XLim', [0.4 numel(cls) + 0.6], 'YLim', P{p, 3}, 'TickDir', 'out');
    ylabel(ax, P{p, 2}); if p == 1, title(ax, w); end
end, end
save_figure(fig, 'ScalpScorers', C);
end
