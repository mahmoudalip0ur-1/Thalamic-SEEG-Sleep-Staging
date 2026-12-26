function REC = load_recordings(C)
% LOAD_RECORDINGS Expert stages, analysis masks and channel tables of all indexed recordings.
% Stage is NaN outside the valid (scored, artifact- and seizure-free) epochs.
files = dir(fullfile(C.INDEX_DIR, 'sub-*_rec-*_index.mat'));
assert(~isempty(files), 'No index files in %s (see README.md).', C.INDEX_DIR);
for k = numel(files):-1:1
    I = load(fullfile(C.INDEX_DIR, files(k).name), 'RecInfo', 'Epochs', 'Channels');
    r = struct('Participant', char(I.RecInfo.Participant), 'Recording', char(I.RecInfo.Recording));
    st = double(I.Epochs.Stage(:)); v = logical(I.Epochs.Valid(:)); st(~v) = NaN;
    r.Stage = st; r.Valid = v; r.nEp = numel(st);
    r.Night = false(r.nEp, 1);
    r.Night(max(1, I.RecInfo.NightEpochs(1)):min(r.nEp, I.RecInfo.NightEpochs(2))) = true;
    r.StartClockSec = I.RecInfo.StartClockSec;
    r.Channels = I.Channels;
    REC(k) = r; %#ok<AGROW>
end
[~, ~, idx] = unique({REC.Participant}, 'stable');
for k = 1:numel(REC), REC(k).ParticipantIdx = idx(k); end
end
