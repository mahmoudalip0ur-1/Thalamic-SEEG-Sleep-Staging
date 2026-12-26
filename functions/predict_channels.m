function sc = predict_channels(mdl, D, grp)
% PREDICT_CHANNELS Stage posteriors of every channel: epochs x channels x 5.
ch = find(D.Mask.(grp));
[E, Cc] = ndgrid(1:D.nEp, ch);
lin = E(:) + (Cc(:) - 1) * D.nEp;
[~, sc] = predict(mdl, [D.L(lin, :), D.Ind.(grp)(Cc(:), :)]);
sc = reshape(single(sc), D.nEp, numel(ch), []);
end
