function f = recording_file(folder, rec, suffix)
% RECORDING_FILE File name of one recording: <folder>/sub-<ID>_rec-<ID>_<suffix>.mat
f = fullfile(folder, sprintf('sub-%s_rec-%s_%s.mat', rec.Participant, rec.Recording, suffix));
end
