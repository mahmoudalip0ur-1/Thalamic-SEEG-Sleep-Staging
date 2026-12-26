function [D, names, IND] = load_features(rec, C)
% LOAD_FEATURES Normalized 108-feature matrix of one recording.
% D.L: rows = epoch + (channel - 1) * nEp, columns = 56 base + 28 band ratios + 24 SleepSEEG features.
F = load(recording_file(C.FEAT_DIR, rec, 'features'), 'EpochFeat', 'EpochSS', 'FeatNames', 'SSNames', 'VarName');
CH = rec.Channels;
assert(isequal(string(F.VarName), string(CH.VarName)), 'Channel order differs between index and features.');
names = [F.FeatNames(:)', ratio_names(C.BAND_NAMES), F.SSNames(:)'];
X = cat(2, F.EpochFeat, band_ratios(F.EpochFeat, F.FeatNames, C.BAND_NAMES), F.EpochSS);
[nEp, nF, nCh] = size(X);
X = normalize_offline(X, rec.Valid);
D.L = reshape(permute(X, [1 3 2]), nEp * nCh, nF);
D.nEp = nEp;
D.Mask.Scalp = CH.Modality == "Scalp";
D.Mask.iEEG  = CH.Modality == "iEEG";
D.Ind.Scalp = single(CH.ScalpRegion == string(C.SCALP_REGIONS));     % channel-type indicators
D.Ind.iEEG  = single(CH.System == string(C.IND_SYSTEMS));
IND.Scalp = strcat('IND_', C.SCALP_REGIONS);
IND.iEEG  = strcat('IND_', C.IND_SYSTEMS);
end
