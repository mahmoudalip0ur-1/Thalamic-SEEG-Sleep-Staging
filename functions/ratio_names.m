function n = ratio_names(bn)
% RATIO_NAMES Names of the features returned by BAND_RATIOS.
[ia, ib] = find(triu(true(numel(bn)), 1));
n = arrayfun(@(k) sprintf('RT_%s_over_%s', bn{ia(k)}, bn{ib(k)}), 1:numel(ia), 'UniformOutput', false);
end
