function T = cells2strings(T)
% CELLS2STRINGS Convert cell columns of a table to logical, numeric or string columns.
for v = T.Properties.VariableNames
    x = T.(v{1});
    if iscell(x)
        if all(cellfun(@(c) islogical(c) && isscalar(c), x)), T.(v{1}) = cell2mat(x);
        elseif all(cellfun(@(c) isnumeric(c) && isscalar(c), x)), T.(v{1}) = cell2mat(x);
        else, T.(v{1}) = string(x); end
    end
end
end
