function U = testable_units(SUB, cfg, classes, C)
% TESTABLE_UNITS Units of the given classes sampled in at least C.MIN_PARTICIPANTS participants.
m = SUB.Classifier == cfg & SUB.Window == "Whole" & ismember(SUB.UnitClass, classes) & ~SUB.SOZExcluded & isfinite(SUB.Kappa);
if ~any(m), U = strings(1, 0); return; end
[g, u] = findgroups(SUB.Unit(m)); n = splitapply(@(s) numel(unique(s)), SUB.Participant(m), g);
U = u(n >= C.MIN_PARTICIPANTS)'; U = U(:)';
end
