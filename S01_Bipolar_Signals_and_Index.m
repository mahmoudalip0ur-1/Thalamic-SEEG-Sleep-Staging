%% S01_Bipolar_Signals_and_Index.m
% =========================================================================
% Step 1 of 10 - Bipolar signals, channel table and epoch index
%
% WHAT IT DOES
%   Bipolar signals, channel table and epoch index for every raw recording.
%   Input formats: README.md.
%     - intracranial signals: bipolar derivations between adjacent contacts
%     - scalp signals: re-referenced to the contralateral mastoid (midline: mean of both mastoids)
%     - resampled to 256 Hz, one variable per channel
%     - excluded: bad contacts, extradural contacts, contacts in cerebrospinal fluid
%   Recordings with 60 min or less of artifact- and seizure-free N2+N3 are skipped.
%
% MANUSCRIPT  Methods 2.1-2.3; Figure 1B; Supplementary Table S2
% INPUT       data/raw (needed only when starting from raw recordings)
% OUTPUT      data/index, data/bipolar_256Hz; channel_map.csv, channel_coverage.csv
% =========================================================================

C = config_study();
build_index(C);

%% ========================================================================

function build_index(C)
rawFiles = dir(fullfile(C.RAW_DIR, 'sub-*_rec-*_raw.mat'));
assert(~isempty(rawFiles), 'No raw recordings in %s (see README.md).', C.RAW_DIR);
L = load(fullfile(C.RAW_DIR, 'channel_labels.mat'), 'Monopolar', 'Bipolar');
MONO = clean_labels(L.Monopolar); BIP = clean_labels(L.Bipolar);

for iF = 1:numel(rawFiles)
    tok = regexp(rawFiles(iF).name, '^sub-(.+)_rec-(.+)_raw\.mat$', 'tokens', 'once');
    RecInfo = struct('Participant', tok{1}, 'Recording', tok{2});
    idxFile = recording_file(C.INDEX_DIR, RecInfo, 'index');
    sigFile = recording_file(C.SIGNAL_DIR, RecInfo, 'bipolar');
    if isfile(idxFile) && isfile(sigFile) && ~C.FORCE, continue; end

    % ---- expert scoring ----
    H = load(recording_file(C.RAW_DIR, RecInfo, 'hypnogram'));
    stage = double(H.stage(:)); n = numel(stage);
    art = mask_of(H, 'artifact', n); sz = mask_of(H, 'seizure', n); nocturnal = mask_of(H, 'nocturnal', n);

    % ---- recording length and inclusion ----
    mf = matfile(fullfile(C.RAW_DIR, rawFiles(iF).name));
    CT = mf.ChannelTable; FsRaw = double(mf.Fs);
    nRaw = size(mf, [char(string(CT.Group(1))) '_Data'], 1);
    nEp = min(n, floor(nRaw / FsRaw / C.EPOCH_SEC));
    stage = stage(1:nEp); nocturnal = nocturnal(1:nEp); clean = ~art(1:nEp) & ~sz(1:nEp);
    n2n3Min = sum(ismember(stage, [2 3]) & clean) * C.EPOCH_SEC / 60;
    if n2n3Min <= C.MIN_N2N3_MIN
        fprintf('  sub-%s rec-%s excluded: %.0f min of N2+N3\n', tok{1}, tok{2}, n2n3Min); continue;
    end

    % ---- channels and signals ----
    Channels = build_channels(tok{1}, CT, MONO, BIP);
    build_signals(mf, Channels, nEp, FsRaw, C, sigFile);

    % ---- index ----
    Epochs = table((1:nEp)', (0:nEp-1)' * C.EPOCH_SEC, stage, ismember(stage, C.STAGE_CODES) & clean, ...
        'VariableNames', {'Epoch','StartSec','Stage','Valid'});
    RecInfo.Fs = C.FS; RecInfo.nEpochs = nEp; RecInfo.StartClockSec = NaN;
    if isfield(H, 'start_clock_sec'), RecInfo.StartClockSec = double(H.start_clock_sec); end
    [RecInfo.NightEpochs, RecInfo.NightSource] = night_window(stage, clean, nocturnal, C);
    save(idxFile, 'RecInfo', 'Epochs', 'Channels', '-v7.3');
    fprintf('  sub-%s rec-%s: %d scalp and %d intracranial channels, %.1f h\n', tok{1}, tok{2}, ...
        sum(Channels.Modality == "Scalp"), sum(Channels.Modality == "iEEG"), nEp * C.EPOCH_SEC / 3600);
end

% ---- channel map and anatomical coverage (Figure 1B, Table S2) ----
REC = load_recordings(C); T = cell(numel(REC), 1);
for k = 1:numel(REC)
    T{k} = REC(k).Channels; T{k}.Participant = repmat(string(REC(k).Participant), height(T{k}), 1);
end
T = vertcat(T{:});
[~, first] = unique(T.Participant + "|" + T.Label, 'stable');
CMAP = T(first, {'Participant','Label','Modality','Structure','System','Nucleus','Family','PairType','SOZ'});
writetable(CMAP, fullfile(C.TAB_DIR, 'channel_map.csv'));
I = CMAP(CMAP.Modality == "iEEG", :);
writetable(groupsummary(I, {'Participant','System','Structure'}), fullfile(C.TAB_DIR, 'channel_coverage.csv'));
end

%% ------------------------------------------------------------------------
function T = clean_labels(T)
for v = {'ID','Channel','Label'}, T.(v{1}) = strtrim(string(T.(v{1}))); end
T.Channel = upper(T.Channel);
end

function m = mask_of(H, name, n)
m = false(n, 1);
if isfield(H, name), v = logical(H.(name)(:)); k = min(n, numel(v)); m(1:k) = v(1:k); end
end

function T = build_channels(participant, CT, MONO, BIP)
% Bipolar pairs and scalp derivations with their anatomical attributes. Labeling of a pair:
%   gray + gray, same structure -> that structure     gray + white -> structure of the gray contact
%   gray + gray, different      -> no structure; system only if shared
%   any thalamic contact        -> thalamic nucleus   white + white -> white-matter control
[sysMap, famMap, scalp] = anatomy_maps();
nm  = upper(strtrim(string(CT.Name))); grp = string(CT.Group); col = double(CT.Column);
tis = lower(string(CT.Tissue)); soz = string(CT.SOZ) == "SOZ"; bad = logical(CT.BadChannel);
M = MONO(MONO.ID == participant, :); B = BIP(BIP.ID == participant, :);
assert(~isempty(M), 'No channel labels for participant %s.', participant);
R = {};
for k = 1:height(B)
    pr = split(B.Channel(k), "-");
    if numel(pr) ~= 2, continue; end
    ia = find(nm == pr(1), 1); ib = find(nm == pr(2), 1);
    if isempty(ia) || isempty(ib), continue; end
    la = M.Label(find(M.Channel == pr(1), 1)); lb = M.Label(find(M.Channel == pr(2), 1));
    if isempty(la), la = ""; end
    if isempty(lb), lb = ""; end
    ca = label_class(la); cb = label_class(lb);
    if bad(ia) || bad(ib) || contains(la, "bad channel") || contains(lb, "bad channel") || ...
            any(ismember(tis([ia ib]), ["extradural","csf","ekg"])) || any(ismember([ca cb], ["EXCL","NONE"]))
        continue;
    end
    [sa, ha] = parse_label(la); [sb, hb] = parse_label(lb);
    nuc = ""; fam = ""; hemi = ha; if hemi == "", hemi = hb; end
    if ca == "THAL" || cb == "THAL"
        parts = strtrim(split(B.Label(k), " / "));
        tp = parts(startsWith(parts, "Thalamus"));
        if ~isempty(tp), tp = tp(1); elseif ca == "THAL", tp = la; else, tp = lb; end
        [st, h2] = parse_label(tp); if h2 ~= "", hemi = h2; end
        nuc = strtrim(erase(st, "Thalamus"));
        if isKey(famMap, char(nuc)), fam = "Thal_" + string(famMap(char(nuc))); end
        st = "Thal_" + nuc; sys = "Thalamus"; ptype = "Thal";
    elseif ca == "WM" && cb == "WM"
        st = "White matter"; sys = "WhiteMatter"; ptype = "WM-WM";
    elseif ca == "WM" || cb == "WM"
        if ca == "GM", st = sa; hemi = ha; else, st = sb; hemi = hb; end
        sys = lookup(sysMap, st); ptype = "GM-WM";
    elseif sa == sb
        st = sa; sys = lookup(sysMap, st); ptype = "GM-GM";
    else
        st = ""; sys = lookup(sysMap, sa); ptype = "GM-GM mixed";
        if sys ~= lookup(sysMap, sb), sys = "Mixed"; end
    end
    R(end+1, :) = {"iEEG", B.Channel(k), pr(1), pr(2), "", grp(ia), col(ia), grp(ib), col(ib), "", 0, ...
        st, sys, hemi, nuc, fam, ptype, soz(ia) || soz(ib), ""}; %#ok<AGROW>
end
isS = grp == "Scalp";
iM1 = find(isS & nm == "M1", 1); iM2 = find(isS & nm == "M2", 1);
gn = fieldnames(scalp);
for g = 1:numel(gn)
    labs = scalp.(gn{g});
    for j = 1:numel(labs)
        ia = find(isS & nm == labs{j}, 1);
        if isempty(ia), continue; end
        lc = labs{j}(end);                                    % odd = left, even = right, Z = midline
        if lc == 'Z', refs = [iM1 iM2];
        elseif mod(str2double(lc), 2) == 1, refs = [iM2 iM1]; refs = refs(1:min(1, numel(refs)));
        else, refs = [iM1 iM2]; refs = refs(1:min(1, numel(refs)));
        end
        rb = ""; cbn = 0; rc = ""; ccn = 0; nb = ""; nc = ""; lab = string(labs{j});
        if numel(refs) >= 1, rb = grp(refs(1)); cbn = col(refs(1)); nb = nm(refs(1)); lab = lab + "-" + nb; end
        if numel(refs) == 2, rc = grp(refs(2)); ccn = col(refs(2)); nc = nm(refs(2)); lab = string(labs{j}) + "-LM"; end
        R(end+1, :) = {"Scalp", lab, nm(ia), nb, nc, grp(ia), col(ia), rb, cbn, rc, ccn, ...
            string(gn{g}), "Scalp", "", "", "", "Scalp", false, string(gn{g})}; %#ok<AGROW>
    end
end
T = cell2table(R, 'VariableNames', {'Modality','Label','ContactA','ContactB','ContactC','GroupA','ColA', ...
    'GroupB','ColB','GroupC','ColC','Structure','System','Hemisphere','Nucleus','Family', ...
    'PairType','SOZ','ScalpRegion'});
T.VarName = compose("ch%03d", (1:height(T))');
T = movevars(T, 'VarName', 'Before', 1);
end

function s = lookup(map, key)
if isKey(map, char(key)), s = string(map(char(key))); else, s = "Other"; end
end

function build_signals(mf, CH, nEp, FsRaw, C, sigFile)
% Raw signals are read in 10-min chunks (4-s overlap), re-derived, resampled and written once per hour.
CHUNK_SEC = 600; OVL_SEC = 4; bufN = 3600 * C.FS;
[pp, qq] = rat(C.FS / FsRaw);
tmpFile = strrep(sigFile, '.mat', '_tmp.mat');
if isfile(tmpFile), delete(tmpFile); end
mo = matfile(tmpFile, 'Writable', true);
nCh = height(CH);
G = unique([CH.GroupA; CH.GroupB(CH.GroupB ~= ""); CH.GroupC(CH.GroupC ~= "")], 'stable');
need = cell(numel(G), 1);
for g = 1:numel(G)
    need{g} = unique([CH.ColA(CH.GroupA == G(g)); CH.ColB(CH.GroupB == G(g)); CH.ColC(CH.GroupC == G(g))]);
end
off = [0; cumsum(cellfun(@numel, need))];
posOf = @(gName, c) off(find(G == gName, 1)) + find(need{find(G == gName, 1)} == c, 1);
iA = zeros(nCh, 1); iB = iA; iC = iA;
for k = 1:nCh
    iA(k) = posOf(CH.GroupA(k), CH.ColA(k));
    if CH.GroupB(k) ~= "", iB(k) = posOf(CH.GroupB(k), CH.ColB(k)); end
    if CH.GroupC(k) ~= "", iC(k) = posOf(CH.GroupC(k), CH.ColC(k)); end
end
totSec = nEp * C.EPOCH_SEC; nRaw = size(mf, [char(G(1)) '_Data'], 1);
starts = 0:CHUNK_SEC:totSec - 1e-9; nC = numel(starts);
BUF = zeros(bufN, nCh, 'single'); fill = 0; bufStart = 1; first = true;
for ci = 1:nC
    ts = starts(ci); te = min(ts + CHUNK_SEC, totSec);
    r1 = max(1, floor((ts - OVL_SEC) * FsRaw) + 1); r2 = min(nRaw, ceil((te + OVL_SEC) * FsRaw));
    X = zeros(r2 - r1 + 1, off(end));
    for g = 1:numel(G)
        c1 = need{g}(1); c2 = need{g}(end);
        blk = mf.([char(G(g)) '_Data'])(r1:r2, c1:c2);
        X(:, off(g)+1:off(g+1)) = double(blk(:, need{g} - c1 + 1));
    end
    D = X(:, iA); hasB = iB > 0; hasC = iC > 0;
    D(:, hasB & ~hasC) = D(:, hasB & ~hasC) - X(:, iB(hasB & ~hasC));
    D(:, hasC) = D(:, hasC) - (X(:, iB(hasC)) + X(:, iC(hasC))) / 2;
    Ds = resample(D, pp, qq);
    k0 = round((ts - (r1 - 1) / FsRaw) * C.FS); nK = round((te - ts) * C.FS);
    Ds = Ds(k0 + 1 : min(k0 + nK, size(Ds, 1)), :); nD = size(Ds, 1);
    if fill == 0, bufStart = round(ts * C.FS) + 1; end
    if fill + nD > bufN
        write_buffer(mo, CH, BUF(1:fill, :), bufStart, first); first = false;
        fill = 0; bufStart = round(ts * C.FS) + 1;
    end
    BUF(fill + (1:nD), :) = single(Ds); fill = fill + nD;
end
if fill > 0, write_buffer(mo, CH, BUF(1:fill, :), bufStart, first); end
mo.Fs = C.FS;
clear mo
movefile(tmpFile, sigFile, 'f');
end

function write_buffer(mo, CH, B, o1, first)
o2 = o1 + size(B, 1) - 1;
for k = 1:height(CH)
    if first, mo.(char(CH.VarName(k))) = B(:, k);
    else, mo.(char(CH.VarName(k)))(o1:o2, 1) = B(:, k); end
end
end
