function [stage, P5] = sleepseeg_combine(PP, C)
% SLEEPSEEG_COMBINE Average SleepSEEG channel probabilities and apply its published decision rule.
% PP: epochs x channels x 7 outputs of SLEEPSEEG_SCORE. stage: codes 0 W, 1 N1, 2 N2, 3 N3, 4 REM.
% P5: probabilities [W N1 N2 N3 REM] composed from the hierarchical models (used for AUC).
% Decision rule from SleepSEEG (von Ellenrieder et al., 2022; CC BY 4.0).
prop = reshape(mean(PP, 2, 'omitnan'), size(PP, 1), 7);
prop(:, 1:4) = prop(:, 1:4) ./ sum(prop(:, 1:4), 2);
[mm, sa] = max(prop(:, 1:4), [], 2); noData = isnan(mm);
sa(sa > 2) = sa(sa > 2) + 1;
sa(sa == 1 & prop(:, 5) < .5) = 3; sa(sa == 2 & prop(:, 6) < .5) = 3; sa(sa == 4 & prop(:, 7) < .5) = 3;
stage = C.SLEEPSEEG_TO_CODES(sa); stage = double(stage(:)); stage(noData) = NaN;
pR = prop(:,1); pW = prop(:,2); pN2 = prop(:,3); pN3 = prop(:,4); q5 = prop(:,5); q6 = prop(:,6); q7 = prop(:,7);
P5 = double([pW.*q6, pR.*(1-q5) + pW.*(1-q6) + pN2.*(1-q7), pN2.*q7, pN3, pR.*q5]);
end
