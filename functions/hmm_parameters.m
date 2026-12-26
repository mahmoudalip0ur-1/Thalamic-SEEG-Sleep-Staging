function [prior, A] = hmm_parameters(P, C)
% HMM_PARAMETERS Stage priors and transition matrix from the training participants.
cnt = sum(vertcat(P.Counts), 1);
prior = (cnt + 1) / sum(cnt + 1);
T = zeros(numel(C.STAGE_CODES));
for k = 1:numel(P), T = T + P(k).Trans; end
A = (T + C.HMM_PSEUDO) ./ sum(T + C.HMM_PSEUDO, 2);
end
