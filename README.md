# Thalamic stereo-EEG enables accurate detection of N2 and N3 sleep — analysis code

MATLAB code for the analyses in the manuscript: detection of scalp-scored N2+N3 sleep from thalamic and other intracranial stereo-EEG (SEEG) channels with two classifiers applied to identical bipolar channels in 30-s epochs: a random forest with hidden Markov decoding (RF + HMM) trained leave-one-participant-out, and the pretrained SleepSEEG algorithm.

The recordings are not included. Data may be made available on reasonable request, in accordance with institutional policies and ethical requirements (see the Data Availability statement).

## Requirements

* MATLAB (R2025b was used for the study)
* Signal Processing Toolbox; Statistics and Machine Learning Toolbox
* Parallel Computing Toolbox (optional)
* `SleepSEEG_models.mat` from SleepSEEG v2.2 ([doi:10.5281/zenodo.15065944](https://doi.org/10.5281/zenodo.15065944)), placed in `functions/` (S04, S10)
* `readNPY.m` from [npy-matlab](https://github.com/kwikteam/npy-matlab), placed in `functions/` (S09)

Electrode localization (CT-MRI co-registration, thalamic nuclei with Lead-DBS and the Morel atlas, AAL3 labels; Methods 2.3) was carried out separately and enters the pipeline as channel labels.

## Setup

1. Place the input files in `data/` (format below). To use other folders, copy `config_local_TEMPLATE.m` to `config_local.m` and edit it; `config_local.m` is excluded from version control.
2. Run the scripts in order from the repository root. All settings are in `config_study.m`. Start with S02 when the bipolar signals are available; S01 is needed only for raw recordings.

To try the code without data, run `addpath functions; make_synthetic_dataset('data')` and then S02 to S08. The signals are artificial and the resulting numbers have no meaning.

## Pipeline

| Script | Step | Manuscript |
|---|---|---|
| `S01_Bipolar_Signals_and_Index.m` | Bipolar derivations at 256 Hz, anatomical labels, valid epochs, night window | Methods 2.1-2.3; Fig. 1B; Supp. Table S2 |
| `S02_Feature_Extraction.m` | 56 base and 24 SleepSEEG features per channel and epoch | Methods 2.4; Supp. Methods S1 |
| `S03_Random_Forest_LOPO.m` | Leave-one-participant-out scalp and intracranial models | Methods 2.4; Supp. Methods S1 |
| `S04_SleepSEEG_Scoring.m` | SleepSEEG on the same channels and epochs | Methods 2.4; Supp. Methods S2 |
| `S05_Channel_Level_Model.m` | Channel-level random-forest outputs | Methods 2.5 |
| `S06_Unit_Evaluation.m` | Metrics for regions, nuclei, fusions, single channels, electrodes and channel-count-matched subsets | Methods 2.5-2.6 |
| `S07_Statistics_and_Tables.m` | Participant-level summaries, mixed-effects models, FDR correction, predictor importance | Table 1; Supp. Tables S3-S6, S8-S10 |
| `S08_Figures.m` | Figures from the results tables | Figs 1C, 2, 3; Supp. Figs S1-S3, S5, S6 |
| `S09_External_Scalp_Scorers.m` | Pretrained scalp-EEG scorers (SLEEPYLAND) | Supp. Table S7; Supp. Fig. S4 |
| `S10_SleepSEEG_Normalization_Windows.m` | SleepSEEG with alternative normalization windows | Supp. Methods S2 |

Shared functions are in `functions/`. Results are written to `results/` (one folder per step; tables as CSV, figures as PNG and SVG). Finished files are reused; set `C.FORCE = true` in `config_study.m` to recompute. Row selection, channel subsets and bootstrap samples use fixed seeds; tree growing follows the global random stream, so forest-based values can differ slightly between runs. The layout of the published figures was finalized separately.

## Data format

File names contain study codes only, without names, record numbers or dates:

```
data/
  index/          sub-P1_rec-01_index.mat      S02-S10
  bipolar_256Hz/  sub-P1_rec-01_bipolar.mat    S02
  sleepyland/     sub-P1_rec-01/<model>/majority/*_PRED.npy, *_PRED.annot    S09
  raw/            S01
```

### Index file

**`RecInfo`** (struct): `Participant`, `Recording`, `Fs` (256), `nEpochs`, `NightEpochs` ([first last] epoch of the night), `NightSource`, `StartClockSec` (start time of day in seconds, `NaN` if unknown; used only by S10).

**`Epochs`** (table, one row per 30-s epoch)

| Column | Content |
|---|---|
| `Epoch`, `StartSec` | epoch number, start relative to the beginning of the recording |
| `Stage` | 0 W, 1 N1, 2 N2, 3 N3, 4 REM, -1 unscored, 5 movement |
| `Valid` | scored epoch without artifact or seizure |

**`Channels`** (table, one row per derivation)

| Column | Content |
|---|---|
| `VarName` | variable holding the signal in the bipolar file (`ch001`, ...) |
| `Modality` | `iEEG` or `Scalp` |
| `Label`, `ContactA`, `ContactB` | derivation and its contacts; thalamic electrodes are identified by `ContactA` without its number |
| `Structure` | AAL3 structure, `Thal_<nucleus>`, `White matter`, scalp region, or empty |
| `System` | anatomical system (`MesialTemporal`, `TemporalNeocortex`, `Thalamus`, `WhiteMatter`, ...; see `functions/anatomy_maps.m`) |
| `Hemisphere`, `Nucleus`, `Family` | `L`/`R`; thalamic nucleus; `Thal_Pulvinar`, `Thal_Intralaminar` or empty |
| `PairType`, `SOZ`, `ScalpRegion` | tissue of the pair; contact in the seizure-onset zone (logical); scalp region |

Text columns are string arrays.

### Bipolar file

`Fs` and one single-precision column vector per channel (`ch001`, `ch002`, ...), each `nEpochs * 30 * 256` samples long, starting at the first epoch.

### Raw recordings (S01 only)

| File in `raw/` | Variables |
|---|---|
| `sub-<P>_rec-<R>_raw.mat` (v7.3) | `Fs`; `<Group>_Data` (samples x channels) for each channel group, scalp group named `Scalp`; `ChannelTable` with `Name`, `Group`, `Column`, `Tissue`, `SOZ` (`"SOZ"` or other), `BadChannel` |
| `sub-<P>_rec-<R>_hypnogram.mat` | `stage` (codes above); optional logical vectors `artifact`, `seizure`, `nocturnal`; optional `start_clock_sec` |
| `channel_labels.mat` | tables `Monopolar` and `Bipolar` with `ID` (participant code), `Channel` (`A1`, `A1-A2`) and `Label` (for example `Hippocampus L`, `Thalamus PuM R`, `White matter L`) |

## Third-party code

`sleepseeg_features.m`, `sleepseeg_score.m` and `sleepseeg_combine.m` are adapted from SleepSEEG (N. von Ellenrieder, CC BY 4.0). Please also cite von Ellenrieder et al., *J. Neural Eng.* 19, 026057 (2022).
