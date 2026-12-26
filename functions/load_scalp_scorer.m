function [pred, P, hasP, nSL, agree] = load_scalp_scorer(folder, nEp, C)
% LOAD_SCALP_SCORER Labels and probabilities of one SLEEPYLAND output folder.
% Labels from *_PRED.annot when present, else argmax of *_PRED.npy (columns W N1 N2 N3 REM).
% Output is truncated or NaN-padded to the number of expert-scored epochs.
pred = []; P = []; hasP = false; nSL = NaN; agree = NaN;
fn = dir(fullfile(folder, '*_PRED.npy')); fa = dir(fullfile(folder, '*_PRED.annot'));
if ~isempty(fn)
    Pr = double(readNPY(fullfile(folder, fn(1).name)));
    if size(Pr, 2) == 5, hasP = true; nSL = size(Pr, 1); [~, ix] = max(Pr, [], 2); labN = C.STAGE_CODES(ix)'; end
end
labA = [];
if ~isempty(fa)
    % columns: class | instance | channel | start | stop | meta  (tab-separated, one header line)
    A = readtable(fullfile(folder, fa(1).name), 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string', ...
        'VariableNamingRule', 'preserve');
    cls = string(A{:, 1}); inst = string(A{:, 2}); t0 = double(A{:, 4});
    keep = cls == "stage"; inst = inst(keep); t0 = t0(keep);
    map = containers.Map({'W','N1','N2','N3','R','REM'}, {0, 1, 2, 3, 4, 4});
    e = round(t0 / C.EPOCH_SEC) + 1; v = nan(max(e), 1);
    for i = 1:numel(e), if isKey(map, char(inst(i))), v(e(i)) = map(char(inst(i))); end, end
    labA = v; if isnan(nSL), nSL = numel(v); end
end
if ~hasP && isempty(labA), return; end
if ~isempty(labA), lab = labA; else, lab = labN; end
if hasP && ~isempty(labA), n = min(numel(labA), numel(labN)); agree = mean(labA(1:n) == labN(1:n), 'omitnan'); end
pred = nan(nEp, 1); n = min(nEp, numel(lab)); pred(1:n) = lab(1:n);
if hasP
    P = nan(nEp, 5); n = min(nEp, size(Pr, 1)); P(1:n, :) = Pr(1:n, :);
else                                                                    % labels only: one-hot (AUC set to NaN later)
    P = nan(nEp, 5); ok = isfinite(pred); P(ok, :) = double(pred(ok) == C.STAGE_CODES);
end
end
