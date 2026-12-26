%% S08_Figures.m
% =========================================================================
% Step 8 of 10 - Figures
%
% WHAT IT DOES
%   Figures from the tables of S06 and S07 (PNG and SVG), for the whole recording and the night.
%     Hypnograms          Figures 1C, 2A      ChannelSubsets, SingleChannels, Electrodes   Figures 3, S6
%     UnitDetection       Figures 2B, 2C, S3  StageHeatmap S1, Confusion S2, PredictorImportance S5
%   Layout and typography of the published figures were finalized separately.
%
% MANUSCRIPT  Figures 1C, 2, 3; Supplementary Figures S1-S3, S5, S6
% INPUT       results/evaluation (S06, S07)
% OUTPUT      results/figures (PNG and SVG)
% =========================================================================

C = config_study();
make_figures(C);

%% ========================================================================

function make_figures(C)
S = load(fullfile(C.EVAL_DIR, 'statistics.mat'));
E = load(fullfile(C.EVAL_DIR, 'evaluation.mat'), 'CONFUSION', 'HYP');
rs = RandStream('mt19937ar', 'Seed', C.RNG_SEED);
fig_hypnograms(E.HYP, C);
for w = C.WINDOWS
    fig_units(S.SUB, w, C, rs);
    fig_subsets(S.SUBS, w, C, rs);
    fig_channels(S.CHAN, w, C, rs);
    fig_electrodes(S.ELEC, w, C);
    fig_heatmap(S.SUM, w, C);
    fig_confusion(E.CONFUSION, w, C);
end
fig_importance(S.IMP, C);
end

%% ------------------------------------------------------------------------
function fig_hypnograms(HYP, C)
REC = load_recordings(C);
k = find(string({REC.Participant}) == C.EXAMPLE_PARTICIPANT & ...
    (C.EXAMPLE_RECORDING == "" | string({REC.Recording}) == C.EXAMPLE_RECORDING), 1);
if isempty(k), k = 1; end
rec = REC(k); t = ((0:rec.nEp - 1)' + 0.5) * C.EPOCH_SEC / 3600;
on = find(rec.Night & ismember(rec.Stage, [1 2 3]), 1);                    % sleep onset
if isempty(on), on = 1; end
t = t - t(on);
rows = {"Expert", rec.Stage};
for c = C.CLASSIFIERS
    key = char(strjoin([string(rec.Participant), string(rec.Recording), c, "Thalamus"], "|"));
    q = find(strcmp(HYP.Key, key), 1);
    if ~isempty(q), rows(end+1, :) = {c + ", thalamic channels", HYP.Stage{q}}; end %#ok<AGROW>
end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 2.8]); ax = axes(fig);
draw_hypnogram(ax, t, rec.Stage, C);
xline(ax, 0, '--', 'Color', [0.5 0.5 0.5]);
xlim(ax, [-0.2, t(find(rec.Night, 1, 'last'))]);
title(ax, sprintf('Participant %s, expert scoring', rec.Participant), 'FontWeight', 'normal');
xlabel(ax, 'Time from sleep onset (h)'); save_figure(fig, 'Hypnogram_night', C);

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 1.7 * size(rows, 1) + 0.6]);
tl = tiledlayout(fig, size(rows, 1), 1, 'TileSpacing', 'compact');
for r = 1:size(rows, 1)
    ax = nexttile(tl); draw_hypnogram(ax, t, rows{r, 2}, C); xlim(ax, t([1 end])');
    ttl = rows{r, 1}; if r > 1, ttl = ttl + sprintf(' (kappa = %.2f)', kappa_labels(rec.Stage, rows{r, 2}, C)); end
    title(ax, ttl, 'FontWeight', 'normal');
end
xlabel(tl, 'Time from sleep onset (h)'); save_figure(fig, 'Hypnogram_whole_recording', C);
end

function draw_hypnogram(ax, t, st, C)
level = [5 3 2 1 4]; y = nan(size(st)); n23 = nan(size(st));               % N3 N2 N1 REM W, bottom to top
for q = 1:5, y(st == C.STAGE_CODES(q)) = level(q); end
hold(ax, 'on'); stairs(ax, t, y, 'k', 'LineWidth', 0.8);
m = ismember(st, [2 3]); n23(m) = y(m); stairs(ax, t, n23, 'Color', C.COL.RF, 'LineWidth', 2);
set(ax, 'YTick', 1:5, 'YTickLabel', {'N3','N2','N1','REM','W'}, 'YLim', [0.5 5.5]); style(ax);
end

function fig_units(SUB, w, C, rs)
U = ["Scalp","iEEG_All","MesialTemporal","Hippocampus","Amygdala","Parahippocampal gyrus","TemporalNeocortex", ...
     "Thalamus","Thal_Pulvinar","Thal_PuM","Thal_PuL","Thal_VPL","Thal_Intralaminar","Thal_Lateral","White matter","Scalp+Thalamus"];
U = U(arrayfun(@(u) count_participants(SUB, "RF+HMM", u, w) >= C.MIN_PARTICIPANTS, U));
if isempty(U), return; end
val = @(c, u, v) SUB.(v)(SUB.Classifier == c & SUB.Unit == u & SUB.Window == w);
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 12]); tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact');
P = {'DetNREM_AUC','N2+N3 AUC',[0.5 1]; 'DetNREM_F1','N2+N3 F1',[0 1]};
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    h1 = dots(ax, arrayfun(@(u) val("RF+HMM", u, P{p, 1}), U, 'UniformOutput', false), -0.15, C.COL.RF, 'o', rs, C);
    h2 = dots(ax, arrayfun(@(u) val("SleepSEEG", u, P{p, 1}), U, 'UniformOutput', false), 0.15, C.COL.SS, 's', rs, C);
    ylim(ax, P{p, 3}); ylabel(ax, P{p, 2}); unit_axis(ax, U);
    if p == 1, legend(ax, [h1 h2], {'RF + HMM','SleepSEEG'}, 'Location', 'southeast', 'Box', 'off'); end
end
ax = nexttile(tl); hold(ax, 'on');
for c = C.CLASSIFIERS
    isRF = c == "RF+HMM"; col = pick(isRF, C.COL.RF, C.COL.SS); x = (1:numel(U)) + pick(isRF, -0.15, 0.15);
    plot(ax, x, arrayfun(@(u) mean(val(c, u, 'DetNREM_Sens'), 'omitnan'), U), '^', 'Color', col, 'MarkerFaceColor', col);
    plot(ax, x, arrayfun(@(u) mean(val(c, u, 'DetNREM_Prec'), 'omitnan'), U), 'v', 'Color', col, 'MarkerFaceColor', 'w');
end
ylim(ax, [0.4 1]); ylabel(ax, 'N2+N3 detection'); unit_axis(ax, U); title(ax, 'Filled: sensitivity, open: precision', 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on'); cols = {'FracFalseNREM_W','FracFalseNREM_N1','FracFalseNREM_REM'};
for c = C.CLASSIFIERS
    M = zeros(numel(U), 3);
    for u = 1:numel(U), for j = 1:3, M(u, j) = mean(val(c, U(u), cols{j}), 'omitnan'); end, end
    M(isnan(M)) = 0;
    b = bar(ax, (1:numel(U)) + pick(c == "RF+HMM", -0.18, 0.18), M, 0.32, 'stacked');
    b(1).FaceColor = C.COL.W; b(2).FaceColor = C.COL.N1; b(3).FaceColor = C.COL.REM;
    if c == "SleepSEEG", set(b, 'FaceAlpha', 0.5); end
end
ylabel(ax, 'False N2+N3 fraction'); unit_axis(ax, U); legend(ax, b, {'Expert W','Expert N1','Expert REM'}, 'Box', 'off', 'Location', 'northwest');
title(ax, 'Solid: RF + HMM, light: SleepSEEG', 'FontWeight', 'normal');
save_figure(fig, "UnitDetection_" + w, C);
end

function fig_subsets(SUBS, w, C, rs)
pools = C.POOLS; col = [0.12 0.47 0.71; 0.85 0.44 0.16; 0.46 0.24 0.56; 0.20 0.55 0.33; 0 0 0];
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 4]); tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
for c = C.CLASSIFIERS
    ax = nexttile(tl); hold(ax, 'on'); H = gobjects(0); L = {};
    for p = 1:numel(pools)
        ks = C.KSET; if pools(p) == "Thalamus", ks = C.KSET_THALAMUS; end
        mu = nan(size(ks)); ci = nan(numel(ks), 2);
        for j = 1:numel(ks)
            v = SUBS.DetNREM_AUC(SUBS.Classifier == c & SUBS.Pool == pools(p) & SUBS.Window == w & SUBS.k == ks(j));
            v = v(isfinite(v)); if numel(v) < C.MIN_PARTICIPANTS, continue; end
            mu(j) = mean(v); ci(j, :) = boot_ci(v, C.N_BOOT, rs);
        end
        x = ks .* 10 .^ (0.012 * (p - 3));
        plot(ax, [x; x], ci', '-', 'Color', col(p, :), 'HandleVisibility', 'off');
        H(end+1) = plot(ax, x, mu, '-o', 'Color', col(p, :), 'MarkerFaceColor', col(p, :), 'LineWidth', 1 + (pools(p) == "Thalamus")); %#ok<AGROW>
        L{end+1} = char(display_name(pools(p))); %#ok<AGROW>
    end
    set(ax, 'XScale', 'log', 'XTick', C.KSET, 'XMinorTick', 'off', 'XLim', [0.85 14], 'YLim', [0.7 1]); style(ax);
    xlabel(ax, 'Number of bipolar channels (k)'); ylabel(ax, 'N2+N3 AUC'); title(ax, c);
end
legend(ax, H, L, 'Location', 'southeast', 'Box', 'off'); save_figure(fig, "ChannelSubsets_" + w, C);
end

function fig_channels(CHAN, w, C, rs)
T = CHAN(CHAN.Window == w & CHAN.Structure ~= "", :); U = strings(1, 0);
for s = [C.SYS_ORDER, "WhiteMatter"]
    for u = unique(T.Structure(T.System == s))'
        if numel(unique(T.Participant(T.Structure == u))) >= C.MIN_PARTICIPANTS, U(end+1) = u; end %#ok<AGROW>
    end
end
if isempty(U), return; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 max(6, 0.6 * numel(U) + 2) 4.5]); ax = axes(fig); hold(ax, 'on');
val = @(c, u) T.DetNREM_AUC(T.Classifier == c & T.Structure == u);
h1 = dots(ax, arrayfun(@(u) val("RF+HMM", u), U, 'UniformOutput', false), -0.15, C.COL.RF, 'o', rs, C);
h2 = dots(ax, arrayfun(@(u) val("SleepSEEG", u), U, 'UniformOutput', false), 0.15, C.COL.SS, 's', rs, C);
ylim(ax, [0.5 1]); ylabel(ax, 'Single channel: N2+N3 AUC'); unit_axis(ax, U);
legend(ax, [h1 h2], {'RF + HMM','SleepSEEG'}, 'Location', 'southwest', 'Box', 'off');
save_figure(fig, "SingleChannels_" + w, C);
end

function fig_electrodes(ELEC, w, C)
T = ELEC(ELEC.Window == w, :); if isempty(T), return; end
K = unique(T(:, {'Participant','Electrode','Hemisphere','Nucleus','nChannels'}), 'rows'); M = nan(height(K), 2);
for k = 1:height(K), for c = 1:2
    r = T.Participant == K.Participant(k) & T.Electrode == K.Electrode(k) & T.Classifier == C.CLASSIFIERS(c);
    M(k, c) = mean(T.DetNREM_AUC(r), 'omitnan');
end, end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 4]); ax = axes(fig);
b = bar(ax, M); b(1).FaceColor = C.COL.RF; b(2).FaceColor = C.COL.SS;
lab = K.Participant + " " + K.Hemisphere + ": " + K.Nucleus + " (n = " + string(K.nChannels) + ")";
set(ax, 'XTick', 1:height(K), 'XTickLabel', lab, 'XTickLabelRotation', 40, 'YLim', [0.5 1]); style(ax);
ylabel(ax, 'Thalamic electrode: N2+N3 AUC'); legend(ax, {'RF + HMM','SleepSEEG'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
save_figure(fig, "Electrodes_" + w, C);
end

function fig_heatmap(SUM, w, C)
S = SUM(SUM.Window == w & ~SUM.SOZExcluded & SUM.nParticipants >= C.MIN_PARTICIPANTS, :);
U = ["Scalp","iEEG_All",C.SYS_ORDER,"White matter"]; U = U(ismember(U, S.Unit));
cols = {'DetW_F1','DetN1_F1','DetN2_F1','DetN3_F1','DetREM_F1','DetREM_AUC','DetNREM_F1','DetNREM_AUC'};
lab = {'W F1','N1 F1','N2 F1','N3 F1','REM F1','REM AUC','N2+N3 F1','N2+N3 AUC'};
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 13 0.35 * numel(U) + 2]); tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
for c = C.CLASSIFIERS
    M = nan(numel(U), numel(cols));
    for u = 1:numel(U)
        r = find(S.Classifier == c & S.Unit == U(u), 1); if isempty(r), continue; end
        for j = 1:numel(cols), M(u, j) = S.([cols{j} '_Mean'])(r); end
    end
    ax = nexttile(tl); im = imagesc(ax, M, [0 1]); set(im, 'AlphaData', isfinite(M)); colormap(ax, parula); annotate_cells(ax, M);
    set(ax, 'XTick', 1:numel(cols), 'XTickLabel', lab, 'XTickLabelRotation', 40, 'YTick', 1:numel(U), 'YTickLabel', display_name(U));
    style(ax); title(ax, c);
end
colorbar(ax); save_figure(fig, "StageHeatmap_" + w, C);
end

function fig_confusion(T, w, C)
P = {"SleepSEEG","iEEG_All"; "SleepSEEG","Thalamus"; "RF+HMM","iEEG_All"; "RF+HMM","MesialTemporal"; "RF+HMM","Thalamus"; "RF+HMM","Scalp"};
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 14 3]); tl = tiledlayout(fig, 1, size(P, 1), 'TileSpacing', 'compact');
for p = 1:size(P, 1)
    ax = nexttile(tl); r = T.Window == w & T.Classifier == P{p, 1} & T.Unit == P{p, 2};
    if sum(r) ~= 5, axis(ax, 'off'); continue; end
    M = T{r, strcat('Pred_', C.STAGE_NAMES)}; M = M ./ max(sum(M, 2), 1);
    imagesc(ax, M, [0 1]); axis(ax, 'square'); colormap(ax, flipud(gray)); annotate_cells(ax, M);
    set(ax, 'XTick', 1:5, 'XTickLabel', C.STAGE_NAMES, 'YTick', 1:5, 'YTickLabel', C.STAGE_NAMES); style(ax);
    title(ax, P{p, 1} + ": " + display_name(P{p, 2}), 'FontWeight', 'normal'); xlabel(ax, 'Predicted'); if p == 1, ylabel(ax, 'Expert'); end
end
save_figure(fig, "Confusion_" + w, C);
end

function fig_importance(IMP, C)
T = IMP(IMP.Model == "iEEG", :); if isempty(T), return; end
T = flipud(T(1:min(20, height(T)), :));
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6 6]); ax = axes(fig); hold(ax, 'on');
barh(ax, 100 * T.MeanImportance, 'FaceColor', C.COL.RF);
errorbar(ax, 100 * T.MeanImportance, 1:height(T), 100 * T.SDImportance, 'horizontal', 'k.', 'CapSize', 0);
set(ax, 'YTick', 1:height(T), 'YTickLabel', T.Feature); style(ax); xlabel(ax, 'Predictor importance (% of total)');
save_figure(fig, 'PredictorImportance', C);
end

%% ------------------------------------------------------------------------
function h = dots(ax, vals, dx, col, mk, rs, C)
% participants (small dots), mean and bootstrap 95% CI
h = plot(ax, NaN, NaN, mk, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
for u = 1:numel(vals)
    v = vals{u}(isfinite(vals{u})); if isempty(v), continue; end
    scatter(ax, u + dx + 0.04 * randn(rs, numel(v), 1), v, 12, col, 'filled', 'MarkerFaceAlpha', 0.4, 'HandleVisibility', 'off');
    ci = boot_ci(v, C.N_BOOT, rs);
    plot(ax, [u u] + dx, ci, '-', 'Color', col, 'LineWidth', 1.4, 'HandleVisibility', 'off');
    plot(ax, u + dx, mean(v), mk, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', 8, 'HandleVisibility', 'off');
end
end

function unit_axis(ax, U)
set(ax, 'XTick', 1:numel(U), 'XTickLabel', display_name(U), 'XTickLabelRotation', 35, 'XLim', [0.4 numel(U) + 0.6]); style(ax);
end

function annotate_cells(ax, M)
for r = 1:size(M, 1), for c = 1:size(M, 2)
    if isfinite(M(r, c)), text(ax, c, r, sprintf('%.2f', M(r, c)), 'HorizontalAlignment', 'center', 'FontSize', 7, 'BackgroundColor', 'w', 'Margin', 0.5); end
end, end
end

function out = pick(cond, a, b)
if cond, out = a; else, out = b; end
end

function style(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 9, 'TickLabelInterpreter', 'none');
end
