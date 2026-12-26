function A = agg_epochs(BS, C, nEp)
% AGG_EPOCHS Sum 2-s block statistics into 30-s epochs.
f = @(M) reshape(sum(reshape(M(:, 1:nEp*C.EP_BLOCKS), size(M,1), C.EP_BLOCKS, nEp), 2), size(M,1), nEp);
fn = {'PSD','LZC','HFD','BandP','BandSd2','BandSdd2','BandPE'};
for i = 1:numel(fn), A.(fn{i}) = f(BS.(fn{i})); end
bb = fieldnames(BS.BB);
for i = 1:numel(bb), A.BB.(bb{i}) = f(BS.BB.(bb{i})); end
end
