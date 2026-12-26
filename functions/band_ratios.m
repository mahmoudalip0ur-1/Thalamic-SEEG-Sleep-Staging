function R = band_ratios(F, names, bn)
% BAND_RATIOS All pairwise differences of the log band powers.
col = cellfun(@(b) find(strcmp(names, ['SP_logBP_' b]), 1), bn);
[ia, ib] = find(triu(true(numel(bn)), 1));
R = F(:, col(ia), :) - F(:, col(ib), :);
end
