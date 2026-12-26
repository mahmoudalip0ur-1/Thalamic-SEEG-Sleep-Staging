function U = evaluation_units(CH, grp)
% EVALUATION_UNITS Channel groups that are averaged at test time.
% Intracranial: all channels, gray matter, anatomical systems, structures / nuclei, nucleus families,
% and the same units without seizure-onset-zone channels ("|nonSOZ").
U = struct('Names', {{}}, 'Idx', {{}}, 'Class', strings(1, 0), 'SOZEx', false(1, 0));
if strcmp(grp, 'Scalp')
    U = add_unit(U, 'Scalp', (1:height(CH))', "Modality", false); return
end
U = add_unit(U, 'iEEG_All', (1:height(CH))', "Modality", false);
U = add_unit(U, 'iEEG_GM', find(CH.System ~= "WhiteMatter"), "Modality", false);
us = unique(CH.System(~ismember(CH.System, ["Mixed","Other"])), 'stable');
for k = 1:numel(us), U = add_unit(U, char(us(k)), find(CH.System == us(k)), "System", false); end
ut = unique(CH.Structure(CH.Structure ~= ""), 'stable');
for k = 1:numel(ut), U = add_unit(U, char(ut(k)), find(CH.Structure == ut(k)), "Structure", false); end
uf = unique(CH.Family(CH.Family ~= ""), 'stable');
for k = 1:numel(uf), U = add_unit(U, char(uf(k)), find(CH.Family == uf(k)), "ThalFamily", false); end
nB = numel(U.Names);
for k = 1:nB
    ix = U.Idx{k}; ns = ix(~CH.SOZ(ix));
    if any(CH.SOZ(ix)) && ~isempty(ns), U = add_unit(U, [U.Names{k} '|nonSOZ'], ns, U.Class(k), true); end
end
end
