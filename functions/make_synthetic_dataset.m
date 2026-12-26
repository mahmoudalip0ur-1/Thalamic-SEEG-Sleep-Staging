function make_synthetic_dataset(dataDir)
% MAKE_SYNTHETIC_DATASET Artificial dataset for testing the pipeline without participant data.
%   make_synthetic_dataset('data')   then run S02 to S08 in order
% Six artificial participants, two 3-h recordings each. Signals are filtered noise whose slow and
% spindle-band amplitude depends on a random hypnogram; they carry no physiological meaning, so the
% resulting numbers are only a check that the code runs.
rs = RandStream('mt19937ar', 'Seed', 1); fs = 256; nEp = 360;
idxDir = fullfile(dataDir, 'index'); sigDir = fullfile(dataDir, 'bipolar_256Hz');
assert(isempty(dir(fullfile(idxDir, '*.mat'))), '%s already contains index files.', idxDir);
for d = {idxDir, sigDir}, if ~exist(d{1}, 'dir'), mkdir(d{1}); end, end
G = {"Scalp","","",4,0.9; "Hippocampus","MesialTemporal","",8,0.5; "Middle temporal gyrus","TemporalNeocortex","",8,0.5; ...
     "Thal_PuM","Thalamus","PuM",3,0.9; "Thal_VPL","Thalamus","VPL",3,0.8; "White matter","WhiteMatter","",8,0.6};
REG = ["Scalp_FrontoPolar","Scalp_Central","Scalp_Temporal","Scalp_Posterior"];
cyc = [0 0 0 1 2 2 3 3 2 4 2 2];                                    % 10-min blocks: W W W N1 N2 ...
slow = [0.4 0.7 1.5 3.0 0.6]; spin = [0.3 0.5 1.5 0.8 0.3];         % amplitude per stage W N1 N2 N3 REM
[b1, a1] = butter(2, [0.5 2] / (fs/2)); [b2, a2] = butter(2, [12 16] / (fs/2)); [b3, a3] = butter(1, 20 / (fs/2));
for p = 1:6
    for r = 1:2
        stage = kron([cyc circshift(cyc, 3) cyc(randperm(rs, 12))]', ones(10, 1));
        RecInfo = struct('Participant', sprintf('P%d', p), 'Recording', sprintf('%02d', r), 'Fs', fs, 'nEpochs', nEp, ...
            'StartClockSec', 21 * 3600, 'NightEpochs', [121 nEp], 'NightSource', "Synthetic");
        Epochs = table((1:nEp)', (0:nEp-1)' * 30, stage, rand(rs, nEp, 1) > 0.03, 'VariableNames', {'Epoch','StartSec','Stage','Valid'});
        T = {}; S = struct('Fs', fs); c = 0; gain = kron(stage + 1, ones(30 * fs, 1));
        for g = 1:size(G, 1)
            for k = 1:G{g, 4}
                c = c + 1; n = nEp * 30 * fs; isS = G{g, 1} == "Scalp"; name = sprintf('X%d%d', g, k);
                x = filter(b3, a3, randn(rs, n, 1)) + G{g, 5} * (8 * filter(b1, a1, randn(rs, n, 1)) .* slow(gain)' + ...
                    3 * filter(b2, a2, randn(rs, n, 1)) .* spin(gain)');
                S.(sprintf('ch%03d', c)) = single(20 * x);
                md = "iEEG"; st = G{g, 1}; reg = ""; sys = G{g, 2};
                if isS, md = "Scalp"; st = REG(k); reg = REG(k); sys = "Scalp"; end
                T(end+1, :) = {string(sprintf('ch%03d', c)), md, string(name), string(name), "", st, sys, "L", G{g, 3}, "", ...
                    "Synthetic", g == 2 && k <= 2, reg}; %#ok<AGROW>
            end
        end
        Channels = cell2table(T, 'VariableNames', {'VarName','Modality','Label','ContactA','ContactB','Structure','System', ...
            'Hemisphere','Nucleus','Family','PairType','SOZ','ScalpRegion'});
        Channels.Family(Channels.Nucleus == "PuM") = "Thal_Pulvinar";
        save(fullfile(idxDir, sprintf('sub-P%d_rec-%02d_index.mat', p, r)), 'RecInfo', 'Epochs', 'Channels', '-v7.3');
        save(fullfile(sigDir, sprintf('sub-P%d_rec-%02d_bipolar.mat', p, r)), '-struct', 'S', '-v7.3');
    end
    fprintf('synthetic participant %d of 6 written\n', p);
end
end
