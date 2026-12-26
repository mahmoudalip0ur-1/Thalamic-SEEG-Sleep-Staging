function R = paired_comparison(MET, cA, uA, cB, uB, fam, mt, win, extra, C, rs)
% PAIRED_COMPARISON Metric mt of (classifier cA, unit uA) minus (cB, uB), paired by recording.
% Reports the participant-level mean difference with bootstrap 95% CI, the number of participants
% with a positive difference, a Wilcoxon signed-rank test on participant means, and the intercept of
% the recording-level mixed model  d ~ 1 + (1|Participant).
mA = MET.Classifier == cA & MET.Unit == uA & MET.Window == win; mB = MET.Classifier == cB & MET.Unit == uB & MET.Window == win;
if ~isempty(extra), mA = mA & extra; mB = mB & extra; end
A = MET(mA, :); B = MET(mB, :);
[~, ia, ib] = intersect(A.Participant + "|" + A.Recording, B.Participant + "|" + B.Recording);
a = A.(mt)(ia); b = B.(mt)(ib); sj = A.Participant(ia);
ok = isfinite(a) & isfinite(b); a = a(ok); b = b(ok); sj = sj(ok); d = a - b;
nS = 0; pS = NaN; pL = NaN; mA_ = NaN; mB_ = NaN; md = NaN; ci = [NaN NaN]; nP = 0; nN = 0; wn = ""; ln = "";
if ~isempty(d)
    [gs, us] = findgroups(sj); nS = numel(us);
    dS = splitapply(@mean, d, gs); mA_ = mean(splitapply(@mean, a, gs)); mB_ = mean(splitapply(@mean, b, gs));
    md = mean(dS); ci = boot_ci(dS, C.N_BOOT, rs); nP = sum(dS > 0); nN = sum(dS < 0);
    if nS >= C.MIN_PARTICIPANTS_WILCOXON, pS = signrank(dS); else, wn = "n < " + C.MIN_PARTICIPANTS_WILCOXON + " participants: descriptive (min attainable p = " + sprintf('%.3g', 2 / 2^nS) + ")"; end
    if nS >= C.MIN_PARTICIPANTS
        within = d - dS(gs);
        if numel(d) <= nS, ln = "one recording per participant";
        elseif std(within) <= 1e-9 * max(1, mean(abs(d))), ln = "no within-participant variation";
        else
            try
                lme = fitlme(table(d, categorical(sj), 'VariableNames', {'d','Participant'}), 'd ~ 1 + (1|Participant)');
                pL = lme.Coefficients.pValue(1);
            catch, ln = "LME failed";
            end
        end
    else, ln = "fewer than " + C.MIN_PARTICIPANTS + " participants";
    end
end
R = table(string(fam), string(win), string(mt), cA + ": " + uA, cB + ": " + uB, nS, numel(d), mA_, mB_, md, ci(1), ci(2), ...
    nP, nN, pS, wn, pL, ln, 'VariableNames', {'Family','Window','Metric','A','B','nParticipants','nRecordings','MeanA','MeanB','MeanDiff', ...
    'CI95_lo','CI95_hi','nPositive','nNegative','p_signrank','Wilcoxon_Note','p_LME','LME_Note'});
end
