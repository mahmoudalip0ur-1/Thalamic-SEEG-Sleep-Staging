%% S06_Unit_Evaluation.m
% =========================================================================
% Step 6 of 10 - Scoring of every evaluation unit against the expert
%
% WHAT IT DOES
%   Score every evaluation unit with both classifiers against the expert, per recording.
%     1) scalp, all intracranial channels, systems, structures, nuclei, nucleus families, white matter
%        and scalp / intracranial fusions (normalized geometric mean of the stage probabilities)
%     2) single bipolar channels and single thalamic electrodes
%     3) random channel subsets matched in size (k = 1-12 and each participant's thalamic channel count)
%   Metrics are computed for the whole recording and for the night.
%
% MANUSCRIPT  Methods 2.5-2.6; Results 3.1-3.4
% INPUT       outputs of S03-S05
% OUTPUT      results/evaluation; recording_unit_metrics.csv, confusion_matrices.csv
% =========================================================================

C = config_study();
evaluate_units(C);

%% ========================================================================

function evaluate_units(C)
outFile = fullfile(C.EVAL_DIR, 'evaluation.mat');
if isfile(outFile) && ~C.FORCE, return; end
REC = load_recordings(C); T = tic;
UM = {}; UV = {}; TM = {}; TV = {}; CK = strings(0, 1); CV = {};       % units, thresholds, confusion
HM = {}; HP = {};                                                     % hypnograms of selected units
PM = {}; PV = {}; KM = {}; KV = {};                                   % channels / electrodes, subsets

for s = 1:numel(REC)
    rec = REC(s); id = {string(rec.Participant), string(rec.Recording)};
    L = load(fullfile(C.RF_DIR, sprintf('fold_sub-%s.mat', rec.Participant)), 'R', 'Prior', 'A');
    SS = load(recording_file(C.SS_DIR, rec, 'sleepseeg'), 'PP', 'ChanIdx');
    CP = load(recording_file(C.CHAN_DIR, rec, 'channels'), 'ChanPost', 'ChanIdx');
    assert(isequal(CP.ChanIdx(:), SS.ChanIdx(:)), 'The two classifiers scored different channels.');
    CH = rec.Channels(CP.ChanIdx, :); nCh = height(CH);

    %% ---- 1) units: random forest + HMM ----
    J = {}; modP = struct();                          % jobs: name, class, SOZ removed, n channels, posteriors
    Rk = L.R(strcmp({L.R.Recording}, rec.Recording));
    for r = 1:numel(Rk)
        for u = 1:numel(Rk(r).UnitNames)
            P = double(Rk(r).UnitPost(:, :, u)); P(~rec.Valid, :) = NaN; name = Rk(r).UnitNames{u};
            J(end+1, :) = {string(name), Rk(r).UnitClass(u), Rk(r).UnitSOZEx(u), Rk(r).UnitNCh(u), P}; %#ok<AGROW>
            if any(strcmp(name, {'Scalp','MesialTemporal','Thalamus','iEEG_GM'})), modP.(name) = P; end
        end
    end
    for f = 1:numel(C.FUSIONS)
        mods = C.FUSIONS{f}; if ~all(isfield(modP, mods)), continue; end
        P = 1; for m = 1:numel(mods), P = P .* modP.(mods{m}); end
        J(end+1, :) = {string(strjoin(mods, '+')), "Fusion", false, NaN, P .^ (1 / numel(mods))}; %#ok<AGROW>
    end
    isLat = CH.System == "Thalamus" & ismember(erase(CH.Nucleus, "Thal_"), C.LATERAL_NUCLEI);
    if any(isLat)                                     % descriptive unit, not part of the FDR families
        P = reshape(double(mean(CP.ChanPost(:, isLat, :), 2)), [], 5); P(~rec.Valid, :) = NaN;
        J(end+1, :) = {"Thal_Lateral", "Descriptive", false, sum(isLat), P};
    end
    for j = 1:size(J, 1)
        if any(J{j, 1} == C.EXCLUDE_UNITS), continue; end
        [pred, post] = decode_hmm(J{j, 5}, L.Prior, L.A, C);
        add_result("RF+HMM", J(j, 1:4), pred, post);
    end

    %% ---- 1) units: SleepSEEG ----
    U = evaluation_units(CH, 'iEEG');
    if any(isLat), U = add_unit(U, 'Thal_Lateral', find(isLat), "Descriptive", false); end
    for u = 1:numel(U.Names)
        if any(string(U.Names{u}) == C.EXCLUDE_UNITS), continue; end
        [pred, post] = sleepseeg_combine(SS.PP(:, U.Idx{u}, :), C);
        add_result("SleepSEEG", {string(U.Names{u}), U.Class(u), U.SOZEx(u), numel(U.Idx{u})}, pred, post);
    end

    %% ---- 2) single channels and thalamic electrodes ----
    lead = regexprep(CH.ContactA, '\d+$', '');
    th = find(CH.System == "Thalamus");
    sets = [num2cell((1:nCh)'), repmat({"Channel"}, nCh, 1)];
    for e = unique(lead(th))', sets(end+1, :) = {th(lead(th) == e), "ThalamicElectrode"}; end %#ok<AGROW>
    for q = 1:size(sets, 1)
        ix = sets{q, 1}; row = CH(ix(1), :);
        nuc = strjoin(unique(erase(CH.Nucleus(ix), "Thal_"), 'stable'), ", ");
        MVq = score_subset(ix);
        for c = 1:2, for w = 1:numel(C.WINDOWS)
            PM(end+1, :) = [id, {C.WINDOWS(w), C.CLASSIFIERS(c), sets{q, 2}, row.Label, lead(ix(1)), row.Structure, ...
                row.System, nuc, row.Hemisphere, row.SOZ, numel(ix)}]; %#ok<AGROW>
            PV{end+1, 1} = MVq(w, :, c); %#ok<AGROW>
        end, end
    end

    %% ---- 3) channel-count-matched subsets ----
    kThal = numel(th);
    rs  = RandStream('mt19937ar', 'Seed', C.RNG_SEED + 1000 * rec.ParticipantIdx + s);
    rsT = RandStream('mt19937ar', 'Seed', C.RNG_SEED + 7000 + 1000 * rec.ParticipantIdx + s);
    for p = C.POOLS
        switch p
            case "iEEG_All",     ip = (1:nCh)';
            case "White matter", ip = find(CH.Structure == "White matter");
            otherwise,           ip = find(CH.System == p);
        end
        n = numel(ip); if n == 0, continue; end
        stream = rs; kl = unique([C.KSET, kThal]);
        if p == "Thalamus", stream = rsT; kl = unique([C.KSET_THALAMUS(C.KSET_THALAMUS <= n), n]); end
        for k = kl(kl >= 1 & kl <= n)
            DR = random_subsets(n, k, C.N_DRAWS, stream); nD = size(DR, 1);
            M = nan(numel(C.WINDOWS), numel(C.METRICS), 2, nD);
            for q = 1:nD, M(:, :, :, q) = score_subset(ip(DR(q, :))); end
            M = mean(M, 4, 'omitnan');
            for c = 1:2, for w = 1:numel(C.WINDOWS)
                KM(end+1, :) = [id, {C.WINDOWS(w), C.CLASSIFIERS(c), p, k, k == kThal, n, nD}]; %#ok<AGROW>
                KV{end+1, 1} = M(w, :, c); %#ok<AGROW>
                if k == kThal                         % matched subsets enter the paired statistics
                    UM(end+1, :) = [id, {C.WINDOWS(w), C.CLASSIFIERS(c), p + "@kThal", "Matched", false, k}]; %#ok<AGROW>
                    UV{end+1, 1} = M(w, :, c); %#ok<AGROW>
                end
            end, end
        end
    end
    fprintf('  sub-%s rec-%s evaluated (%.1f min elapsed)\n', rec.Participant, rec.Recording, toc(T) / 60);
end

mcols = cellstr(C.METRICS);
UNITS = [to_table(UM, {'Participant','Recording','Window','Classifier','Unit','UnitClass','SOZExcluded','nChannels'}), ...
         array2table(vertcat(UV{:}), 'VariableNames', mcols)];
THRESH = [to_table(TM, {'Participant','Recording','Window','Classifier','Unit'}), array2table(vertcat(TV{:}), ...
          'VariableNames', {'Tau','nFlagged','nTrue','TP','Coverage','Precision','FracFlag_W','FracFlag_N1','FracFlag_REM'})];
CHANNELS = [to_table(PM, {'Participant','Recording','Window','Classifier','Level','Label','Electrode','Structure', ...
          'System','Nucleus','Hemisphere','SOZ','nChannels'}), array2table(vertcat(PV{:}), 'VariableNames', mcols)];
SUBSETS = [to_table(KM, {'Participant','Recording','Window','Classifier','Pool','k','IsKThal','nPool','nDraws'}), ...
          array2table(vertcat(KV{:}), 'VariableNames', mcols)];
CONFUSION = confusion_table(CK, CV, C);
HYP = struct('Key', {HM(:)}, 'Stage', {HP(:)}); %#ok<NASGU>
save(outFile, 'UNITS', 'THRESH', 'CHANNELS', 'SUBSETS', 'CONFUSION', 'HYP', '-v7.3');
writetable(UNITS, fullfile(C.TAB_DIR, 'recording_unit_metrics.csv'));
writetable(CONFUSION, fullfile(C.TAB_DIR, 'confusion_matrices.csv'));

    function add_result(clsN, jobN, predN, postN)
        % append the metrics of one unit; pooled confusion matrices and thresholds for full units only
        [MVu, CMu, THu] = evaluate_windows(rec, predN, postN, C);
        for iw = 1:numel(C.WINDOWS)
            UM(end+1, :) = [id, {C.WINDOWS(iw), clsN}, jobN]; UV{end+1, 1} = MVu(iw, :);
            if jobN{3}, continue; end
            TM = [TM; repmat([id, {C.WINDOWS(iw), clsN, jobN{1}}], numel(C.TAU), 1)]; TV{end+1, 1} = THu(:, :, iw);
            key = C.WINDOWS(iw) + "|" + clsN + "|" + jobN{1}; ik = find(CK == key, 1);
            if isempty(ik), CK(end+1, 1) = key; CV{end+1, 1} = CMu(:, :, iw); else, CV{ik} = CV{ik} + CMu(:, :, iw); end
        end
        if any(jobN{1} == ["Scalp","iEEG_All","Thalamus"])
            HM{end+1} = char(strjoin([id{1}, id{2}, clsN, jobN{1}], "|")); HP{end+1} = predN;
        end
    end

    function MVs = score_subset(chSet)
        % both classifiers on the channels chSet: windows x metrics x classifier
        Pf = reshape(double(mean(CP.ChanPost(:, chSet, :), 2)), [], 5); Pf(~rec.Valid, :) = NaN;
        [pr, po] = decode_hmm(Pf, L.Prior, L.A, C);
        MVs = evaluate_windows(rec, pr, po, C);
        [pr, po] = sleepseeg_combine(SS.PP(:, chSet, :), C);
        MVs(:, :, 2) = evaluate_windows(rec, pr, po, C);
    end
end

%% ------------------------------------------------------------------------
function T = to_table(M, names)
T = cells2strings(cell2table(M, 'VariableNames', names));
end
