function T = transition_counts(st, codes)
% TRANSITION_COUNTS Stage-to-stage transition counts of one hypnogram.
a = st(1:end-1); b = st(2:end); ok = isfinite(a) & isfinite(b);
[~, ia] = ismember(a(ok), codes); [~, ib] = ismember(b(ok), codes);
T = accumarray([ia ib], 1, [numel(codes) numel(codes)]);
end
