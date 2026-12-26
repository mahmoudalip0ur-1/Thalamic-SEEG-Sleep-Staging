%% S03_Random_Forest_LOPO.m
% =========================================================================
% Step 3 of 10 - Random forests, leave-one-participant-out
%
% WHAT IT DOES
%   Leave-one-participant-out random forests (one scalp and one intracranial model per fold).
%   Training rows are class-balanced channel-epochs of the other participants. Channel posteriors of the
%   held-out participant are averaged within each evaluation unit and stored with the HMM parameters.
%
% MANUSCRIPT  Methods 2.4; Supplementary Methods S1
% INPUT       results/features (S02)
% OUTPUT      results/random_forest
% =========================================================================

C = config_study();
train_random_forest(C);

%% ========================================================================

function train_random_forest(C)
REC = load_recordings(C); nRec = numel(REC);
GROUPS = {'Scalp','iEEG'};

% ---- candidate training rows (cached) ----
poolFile = fullfile(C.RF_DIR, 'training_pool.mat');
if isfile(poolFile) && ~C.FORCE
    Q = load(poolFile); POOL = Q.POOL; FEAT_NAMES = Q.FEAT_NAMES; IND_NAMES = Q.IND_NAMES;
    assert(numel(POOL) == nRec, 'training_pool.mat does not match the index files; delete it and rerun.');
else
    POOL = struct('Scalp', cell(nRec, 1), 'iEEG', [], 'Counts', [], 'Trans', []);
    for k = 1:nRec
        [D, FEAT_NAMES, IND_NAMES] = load_features(REC(k), C);
        rs = RandStream('mt19937ar', 'Seed', C.RNG_SEED + k);
        for g = 1:numel(GROUPS)
            grp = GROUPS{g}; ch = find(D.Mask.(grp));
            Xs = {zeros(0, size(D.L, 2) + numel(IND_NAMES.(grp)), 'single')}; ys = {zeros(0, 1)};
            for c = C.STAGE_CODES
                ek = find(REC(k).Stage == c);
                if isempty(ek) || isempty(ch), continue; end
                n = numel(ek) * numel(ch);
                pick = randperm(rs, n, min(n, C.POOL_PER_CLASS));
                [ie, ic] = ind2sub([numel(ek) numel(ch)], pick(:));
                lin = ek(ie) + (ch(ic) - 1) * D.nEp;
                Xs{end+1} = [D.L(lin, :), D.Ind.(grp)(ch(ic), :)]; %#ok<AGROW>
                ys{end+1} = repmat(c, numel(lin), 1);              %#ok<AGROW>
            end
            POOL(k).(grp) = struct('X', vertcat(Xs{:}), 'y', vertcat(ys{:}));
        end
        POOL(k).Counts = arrayfun(@(c) sum(REC(k).Stage == c), C.STAGE_CODES);
        POOL(k).Trans  = transition_counts(REC(k).Stage, C.STAGE_CODES);
    end
    save(poolFile, 'POOL', 'FEAT_NAMES', 'IND_NAMES', '-v7.3', '-nocompression');
end

% ---- folds ----
for i = 1:max([REC.ParticipantIdx])
    te = find([REC.ParticipantIdx] == i); tr = find([REC.ParticipantIdx] ~= i);
    foldFile = fullfile(C.RF_DIR, sprintf('fold_sub-%s.mat', REC(te(1)).Participant));
    if isfile(foldFile) && ~C.FORCE, continue; end
    t = tic; MDL = struct(); Importance = struct();
    [Prior, A] = hmm_parameters(POOL(tr), C);
    for g = 1:numel(GROUPS)
        grp = GROUPS{g};
        [X, y] = pool_rows(POOL, tr, grp);
        if isempty(y), continue; end
        pick = balanced_rows(y, C.STAGE_CODES, C.MAX_TRAIN_ROWS, C.RNG_SEED + i);
        MDL.(grp) = train_rf(X(pick, :), y(pick), C);
        Importance.(grp) = predictorImportance(MDL.(grp));
    end
    R = {};
    for s = te
        D = load_features(REC(s), C);
        for g = 1:numel(GROUPS)
            grp = GROUPS{g};
            if ~isfield(MDL, grp) || ~any(D.Mask.(grp)), continue; end
            sc = predict_channels(MDL.(grp), D, grp);
            U = evaluation_units(REC(s).Channels(D.Mask.(grp), :), grp);
            UP = zeros(D.nEp, size(sc, 3), numel(U.Names), 'single');
            for u = 1:numel(U.Names), UP(:, :, u) = mean(sc(:, U.Idx{u}, :), 2); end
            R{end+1} = struct('Recording', REC(s).Recording, 'Group', grp, 'UnitNames', {U.Names}, ...
                'UnitClass', U.Class, 'UnitSOZEx', U.SOZEx, 'UnitNCh', cellfun(@numel, U.Idx), 'UnitPost', UP); %#ok<AGROW>
        end
    end
    R = [R{:}];
    save(foldFile, 'R', 'Prior', 'A', 'Importance', 'FEAT_NAMES', 'IND_NAMES', '-v7.3');
    fprintf('  fold %s (%.1f min)\n', REC(te(1)).Participant, toc(t) / 60);
end
end
