function [ne, src] = night_window(st, clean, nocturnal, C)
% NIGHT_WINDOW First and last epoch of the nocturnal sleep period.
% Uses the annotated period when available, otherwise the longest scored sleep period +/- C.NIGHT_PAD_MIN.
k = find(nocturnal);
if ~isempty(k), ne = [k(1) k(end)]; src = "NocturnalLabel"; return; end
sl = ismember(st, 1:4) & clean; idx = find(sl);
if isempty(idx), ne = [1 numel(st)]; src = "WholeRecording"; return; end
gap = round(10 * 60 / C.EPOCH_SEC);
brk = [0; find(diff(idx) > gap); numel(idx)];
[~, j] = max(idx(brk(2:end)) - idx(brk(1:end-1) + 1));
a = idx(brk(j) + 1); b = idx(brk(j + 1)); pad = round(C.NIGHT_PAD_MIN * 60 / C.EPOCH_SEC);
ne = [max(1, a - pad) min(numel(st), b + pad)]; src = "LongestSleepPeriod";
end
