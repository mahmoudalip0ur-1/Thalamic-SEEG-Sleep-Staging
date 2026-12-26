function n = count_participants(SUB, cfg, unit, win)
% COUNT_PARTICIPANTS Number of participants with a value for this classifier, unit and window.
n = numel(unique(SUB.Participant(SUB.Classifier == cfg & SUB.Unit == unit & SUB.Window == win & isfinite(SUB.Kappa))));
end
