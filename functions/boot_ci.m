function ci = boot_ci(x, B, rs)
% BOOT_CI Bootstrap 95% confidence interval of the mean (B resamples, random stream rs).
x = x(isfinite(x)); ci = [NaN NaN]; if numel(x) < 2, return; end
bm = mean(x(randi(rs, numel(x), numel(x), B)), 1); ci = prctile(bm, [2.5 97.5]);
end
