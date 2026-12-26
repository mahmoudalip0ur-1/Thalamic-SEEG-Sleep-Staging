function [X, y] = pool_rows(POOL, idx, grp)
% POOL_ROWS Stack the training rows of the selected recordings.
P = [POOL(idx).(grp)];
X = vertcat(P.X); y = vertcat(P.y);
end
