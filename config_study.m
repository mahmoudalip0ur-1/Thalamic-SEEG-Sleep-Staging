function C = config_study()
%CONFIG_STUDY  Folder layout and analysis settings for all scripts.
%
%   C = config_study() returns the settings used by S01-S10. Every script calls this function first.
%   To use folders outside the repository, copy config_local_TEMPLATE.m to config_local.m and edit
%   it; config_local.m is excluded from version control (see .gitignore).
%
%   Default layout (relative to the repository root)
%     data/index/, data/bipolar_256Hz/    input of the analysis (format: README.md)
%     data/raw/                           raw recordings, S01 only
%     data/sleepyland/                    output of the external scalp scorers, S09 only
%     results/                            one folder per step, plus tables/ and figures/

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
dataDir    = fullfile(root, 'data');
resultsDir = fullfile(root, 'results');
if exist(fullfile(root, 'config_local.m'), 'file') == 2
    [dataDir, resultsDir] = config_local();
end

%% Folders
C.RAW_DIR    = fullfile(dataDir, 'raw');            % S01 only (see README.md)
C.INDEX_DIR  = fullfile(dataDir, 'index');          % hypnogram + channel table per recording
C.SIGNAL_DIR = fullfile(dataDir, 'bipolar_256Hz');  % bipolar / scalp signals per recording
C.SCORER_DIR = fullfile(dataDir, 'sleepyland');     % output of the external scalp scorers (S09)
C.MODEL_DIR  = fullfile(root, 'functions');         % SleepSEEG_models.mat, readNPY.m
C.FEAT_DIR   = fullfile(resultsDir, 'features');
C.RF_DIR     = fullfile(resultsDir, 'random_forest');
C.SS_DIR     = fullfile(resultsDir, 'sleepseeg');
C.CHAN_DIR   = fullfile(resultsDir, 'channel_posteriors');
C.EVAL_DIR   = fullfile(resultsDir, 'evaluation');
C.TAB_DIR    = fullfile(resultsDir, 'tables');
C.FIG_DIR    = fullfile(resultsDir, 'figures');
for d = {C.INDEX_DIR, C.SIGNAL_DIR, C.FEAT_DIR, C.RF_DIR, C.SS_DIR, C.CHAN_DIR, C.EVAL_DIR, C.TAB_DIR, C.FIG_DIR}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end
C.FORCE = false;                       % true = recompute files that already exist

%% Recordings and sleep stages
C.FS          = 256;                   % sampling rate of the analyzed signals (Hz)
C.EPOCH_SEC   = 30;
C.STAGE_CODES = [0 1 2 3 4];           % W N1 N2 N3 REM (-1 unscored, 5 movement)
C.STAGE_NAMES = {'W','N1','N2','N3','REM'};
C.MIN_N2N3_MIN = 60;                   % inclusion: more than 60 min of clean N2+N3
C.NIGHT_PAD_MIN = 30;                  % padding when the night is not annotated

%% Features
C.BANDS      = [0.5 2; 2 4; 4 8; 8 12; 12 16; 16 30; 30 58; 62 118];
C.BAND_NAMES = {'SO','Delta','Theta','Alpha','Sigma','Beta','Gamma','HGamma'};
C.HP_HZ = 0.3;  C.NOTCH_HZ = [58 62];  C.BAND_FILT_ORDER = 3;
C.BLOCK_N = 512;  C.EP_BLOCKS = 15;    % 2-s blocks, 15 per epoch
C.PSD_FMAX = 118;  C.APER_FIT_HZ = [2 40];  C.SLOPE_HI_HZ = [30 45];  C.HFD_KMAX = 8;
C.SEG_EPOCHS = 120;  C.SEG_OVL_SEC = 60;  C.PAD_SEC = 10;   % segment-wise zero-phase filtering

%% Random forest and hidden Markov model
C.RF_TREES = 100;  C.RF_MIN_LEAF = 5;
C.MAX_TRAIN_ROWS = 120000;             % class-balanced training rows per model
C.POOL_PER_CLASS = 4000;               % candidate rows per stage and recording
C.HMM_PSEUDO = 1;
C.SCALP_REGIONS = {'Scalp_FrontoPolar','Scalp_Central','Scalp_Temporal','Scalp_Posterior'};
C.IND_SYSTEMS   = {'MesialTemporal','TemporalNeocortex','Thalamus','WhiteMatter'};
C.RNG_SEED = 7;
C.USE_PARALLEL = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
C.RF_OPTS = statset('UseParallel', C.USE_PARALLEL);

%% SleepSEEG
C.SLEEPSEEG_VERSION  = 'BEA';          % version blind to epileptic activity
C.SLEEPSEEG_TO_CODES = [4 0 1 2 3];    % SleepSEEG 1..5 = R W N1 N2 N3

%% Evaluation
C.CLASSIFIERS = ["RF+HMM","SleepSEEG"];
C.WINDOWS = ["Whole","Night"];         % whole recording, nocturnal sleep period
C.TAU     = [0.5 0.6 0.7 0.8 0.9 0.95];          % N2+N3 probability thresholds
C.KSET    = [1 2 3 4 6 8 12];                    % channel-count subsets
C.KSET_THALAMUS = [1 2 3 4 6];
C.N_DRAWS = 30;                                  % random subsets per k
C.POOLS   = ["iEEG_All","White matter","MesialTemporal","TemporalNeocortex","Thalamus"];
C.FUSIONS = {{'Scalp','MesialTemporal'}, {'Scalp','Thalamus'}, {'MesialTemporal','Thalamus'}, ...
             {'Scalp','MesialTemporal','Thalamus'}, {'Scalp','iEEG_GM'}};
C.LATERAL_NUCLEI = ["VA","VL","VPL","VPM"];      % lateral thalamus family
C.EXCLUDE_UNITS  = ["WhiteMatter","GM_Unlabelled","Gray matter, no AAL3 label"];   % duplicate / not anatomical
C.SYS_ORDER = ["MesialTemporal","TemporalNeocortex","Frontal","InsulaOperculum","Cingulate", ...
               "Sensorimotor","Parietal","Occipital","BasalGanglia","Thalamus"];
C.DET = {'W','N1','N2','N3','REM','NREM'};       % one-vs-rest targets; NREM = N2+N3
C.METRICS = ["N","Acc","Kappa","MacroF1"];
for d = 1:numel(C.DET)
    C.METRICS = [C.METRICS, "Det" + C.DET{d} + "_" + ["Sens","Prec","F1","Spec","AUC"]];
end
C.METRICS = [C.METRICS, "FalseNREM_W","FalseNREM_N1","FalseNREM_REM","PredNREM_n","TrueNREM_n"];

%% Statistics
C.STAT_METRICS = ["Kappa","Acc","MacroF1","DetW_F1","DetN1_F1","DetN2_F1","DetN3_F1","DetREM_F1", ...
                  "DetNREM_F1","DetNREM_Sens","DetNREM_Prec","DetNREM_Spec","DetNREM_AUC","DetREM_AUC"];
C.MIN_PARTICIPANTS = 3;                % a unit needs this many participants to be tested or plotted
C.MIN_PARTICIPANTS_WILCOXON = 6;
C.N_BOOT = 2000;

%% Figures
C.EXAMPLE_PARTICIPANT = "P5";          % Figures 1C and 2A
C.EXAMPLE_RECORDING   = "";            % "" = first recording of that participant
C.FONT = 'Arial';  C.DPI = 300;
C.COL.RF = [0.13 0.47 0.71];  C.COL.SS = [0.84 0.45 0.16];
C.COL.W  = [0.85 0.33 0.10];  C.COL.N1 = [0.93 0.69 0.13];  C.COL.REM = [0.49 0.18 0.56];
end
