function mdl = train_rf(X, y, C)
% TRAIN_RF Bagged classification trees with sqrt(p) predictors per split.
t = templateTree('MinLeafSize', C.RF_MIN_LEAF, 'NumVariablesToSample', max(1, round(sqrt(size(X, 2)))), 'Reproducible', true);
mdl = compact(fitcensemble(X, y, 'Method', 'Bag', 'NumLearningCycles', C.RF_TREES, 'Learners', t, ...
    'ClassNames', C.STAGE_CODES, 'Options', C.RF_OPTS));
end
