function [pred, post] = decode_hmm(P, prior, A, C)
% DECODE_HMM Viterbi stage labels and forward-backward posteriors of one unit.
% P: epochs x 5 class-balanced forest outputs (scaled likelihoods); rows of NaN = excluded epochs.
prior = prior(:)'; ok = all(isfinite(P), 2);
pred = double(reshape(C.STAGE_CODES(viterbi(P, A, prior)), [], 1)); pred(~ok) = NaN;
post = forward_backward(P, A, prior);
end
