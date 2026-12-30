# iEEGLAB

EEGLAB plugin for intracranial EEG (stereo-EEG and ECoG), with a focus on
cortico-cortical evoked potentials (CCEP) from single-pulse electrical
stimulation. Every step runs from the EEGLAB menus or from a script.

<p align="center">
  <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/6_vis_elecs3_opt.gif" width="70%" alt="sEEG electrodes on the participant's pial surface">
  <br>
  <em>sEEG electrodes on the participant's pial surface</em>
</p>

## What it does

| Step | Menu (iEEGLAB >) | Function |
|---|---|---|
| Read a raw recording of a BIDS dataset (MEF3, BrainVision, EDF, .set): brain channels by default, with the ECG and PPG kept aside for heart-brain analyses (EMG and other types on request), optionally only some stimulation sites, in single precision | Import raw recording | `pop_ieeglab_import`, `ieeglab_import` |
| Or import a whole BIDS dataset with EEGLAB (every channel, double precision: fine for short recordings) | File > Import data > From BIDS folder structure | `pop_importbids` (EEG-BIDS) |
| Or FieldTrip epochs (`ft_preprocessing` output) with their electrode positions | Import FieldTrip epochs (.mat) | `ieeglab_import_fieldtrip` |
| Electrode coordinates, events and clinician channel labels from the BIDS files | Load electrode coordinates and events | `ieeglab_load` |
| The brain every brain figure is drawn on, chosen once (else the one matching the coordinates) | Choose brain surfaces | `pop_ieeglab_surfaces` |
| Pial surfaces from the participant's T1 MRI, when the dataset shares none (runs FreeSurfer in the background, to be installed separately) | Build brain surfaces from the T1 MRI (FreeSurfer) | `pop_ieeglab_freesurfer`, `ieeglab_freesurfer` |
| Electrodes on the brain | Visualize electrodes | `ieeglab_vis_elec` |
| Stimulation-artifact blanking, line-noise removal, filtering, epoching, trial and channel rejection, baseline | Preprocess iEEG data | `ieeglab_preprocess` |
| Re-referencing: CARLA (CCEP), common average, lowest-variance subset, ICA-based, bipolar, Laplacian, custom montages (e.g. a local average) | iEEG re-referencing | `pop_ieeglab_reref`, `ieeglab_montage` |
| Power spectrum of each contact; time-frequency power and band power (high-frequency activity by default), on the brain, with a permutation test of each contact's band power against its baseline | Frequency analysis | `pop_ieeglab_spectral`, `ieeglab_spectral`, `ieeglab_band_stats` |
| Fuzzy or sample entropy, fractal dimension or the aperiodic exponent of each contact (a fit with a knee, 1 to 45 Hz, by default), computed by the ASCENT plugin, which the menu offers to install; on the brain, or as bars by lead | Entropy and aperiodic activity (ASCENT) | `pop_ieeglab_ascent`, `ieeglab_ascent`, `ieeglab_plot_ascent` |
| Average of the epochs of every channel, as an image (channels by time) | Plot average of epochs, every channel (heatmap) | `ieeglab_plot_heatmap` |
| CRP (sEEG) and N1 (ECoG) with permutation statistics; connectivity matrix | CCEP analysis (N1, CRP, connectivity) | `ieeglab_stats_subject` |
| Basis profile curves (CCEP): the few response shapes that the stimulation sites evoke at one channel, and which sites evoke each | Basis profile curves of one channel (CCEP) | `pop_ieeglab_bpc`, `ieeglab_bpc`, `ieeglab_plot_bpc` |
| Phase consistency across trials (ITPC, pairwise phase consistency) and whether power rises with it (if not, a phase reset or a response too weak for its power to show) | Phase consistency across trials (ITPC) | `pop_ieeglab_phase`, `ieeglab_phase`, `ieeglab_plot_phase` |
| Conditions of a task compared at every contact (evoked responses, band power, time-frequency power), as ERPs on the scalp: a permutation test over trials, clusters over time, false discovery rate over contacts | Compare conditions | `pop_ieeglab_contrast`, `ieeglab_contrast`, `ieeglab_plot_contrast` |
| Heartbeat-evoked responses (HEP, HRSP, HRPC) of every contact against surrogate heartbeats, and whether they are a phase reset or an added wave, with the BrainBeats plugin (the ECG kept aside by the import) | Tools > BrainBeats | `brainbeats_process` (BrainBeats) |
| One site-contact pair (CRP), the connectivity matrix, values on the brain (grids painted on the cortex, depth contacts as clouds, as FieldTrip) | Plot CRP of one site and contact; Plot connectivity matrix; Plot electrode values on brain | `ieeglab_plot_crp`, `ieeglab_plot_ccep_matrix`, `ieeglab_topoplot` |
| Export (TSV, JSON, MAT) | Export results | `ieeglab_export` |

## Installation

1. Install [EEGLAB](https://github.com/sccn/eeglab), which includes the
   **firfilt** and **EEG-BIDS** plugins that iEEGLAB uses. For raw BIDS data
   also install, from *File > Manage EEGLAB extensions*, **MEF3** (Mayo MEF3
   files), **bva-io** (BrainVision) or **Biosig** (EDF, BDF).
2. Install iEEGLAB: download the latest
   [release](https://github.com/sccn/iEEGLAB/releases) (`iEEGLAB1.3.1.zip`) and
   unzip it into `eeglab/plugins/`, or clone this repository there. The EEGLAB
   extension manager lists 1.3.1 once its list is updated. Laplacian, basis profile curves and phase consistency are in the development version (clone the repository) until the next release.
3. Start EEGLAB and run *iEEGLAB > Check installation*
   (`ieeglab_check_install`), which lists anything missing. The iEEGLAB menu is
   right of *Help*:

   <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/00_eeglab_start.png" width="360" alt="EEGLAB with the iEEGLAB menu">

   *Help > iEEGLAB documentation* (also at the bottom of the iEEGLAB menu)
   opens this page, each tutorial below, the menu-by-menu walkthrough shipped
   with the plugin, the tutorial script, and the help of each menu's function.

The menus and the tutorials need no MATLAB toolbox. With the Signal Processing
Toolbox, CARLA also removes the line noise before ranking the channels.

- **Mac with Apple silicon**: compile the MEF3 reader. Its C files are in the
  MEF3 plugin folder: in MATLAB, go to `eeglab/plugins/MEF3v1.2.2` and run the
  five `mex` lines under
  [Building from source](https://github.com/MultimodalNeuroimagingLab/matmef#building-from-source).
  With MATLAB R2025b, Apple's Command Line Tools were enough.
- **fsaverage** (for coordinates in fsaverage or MNI space, such as the ECoG
  tutorial): FreeSurfer has it, or get it once from Python with
  `import mne; mne.datasets.fetch_fsaverage()` (if MNE says its download folder
  does not exist, create it first). iEEGLAB uses only `surf/lh.pial` and
  `surf/rh.pial`.
- **FreeSurfer** (only to build brain surfaces that a dataset does not share):
  it is free and runs on Linux and macOS; on Windows, install it inside WSL
  (`wsl --install` in PowerShell, then the
  [Linux package](https://surfer.nmr.mgh.harvard.edu/fswiki/rel7downloads)).
  Save the free [license file](https://surfer.nmr.mgh.harvard.edu/registration.html)
  as `license.txt` in the FreeSurfer folder.

## Tutorials

Step by step through the EEGLAB menus. Each step gives what you should get, the
window or figure that opens, and the same step from the command line.

| Tutorial | Data |
|---|---|
| [sEEG: cortico-cortical evoked potentials](https://github.com/sccn/iEEGLAB/wiki/1-sEEG-CCEP-ds004696): import, preprocessing, CARLA, CRP, connectivity matrix, time-frequency power, bipolar montage | ds004696 sub-02 |
| [ECoG: cortico-cortical evoked potentials](https://github.com/sccn/iEEGLAB/wiki/2-ECoG-CCEP-ds004080): the same on fsaverage, with the common average and the N1 | ds004080 sub-ccepAgeUMCU02 |
| [FieldTrip tutorial data](https://github.com/sccn/iEEGLAB/wiki/3-FieldTrip-tutorial-data): common average of the grids, bipolar depth leads, high-frequency activity, against FieldTrip | FieldTrip's SubjectUCI29 |
| [Re-referencing compared](https://github.com/sccn/iEEGLAB/wiki/4-Re-referencing-compared): six schemes against the published CRP | ds004696 sub-02, full recording |
| [CARLA on its authors' data](https://github.com/sccn/iEEGLAB/wiki/5-CARLA-ds004977): the recording of their Figure 5, against the common average | ds004977 sub-1, run 2 |
| [Laplacian, basis profile curves, phase](https://github.com/sccn/iEEGLAB/wiki/6-Laplacian-profile-curves-phase): the Laplacian reference, the response shapes of one contact, phase consistency and power | ds004696 sub-02, full recording |
| [Condition contrasts](https://github.com/sccn/iEEGLAB/wiki/7-Condition-contrasts-ds004194): faces against buildings in a visual task, evoked responses, high-frequency activity and time-frequency power, against FieldTrip | ds004194 sub-p12, four runs |
| [Heartbeat-evoked responses with BrainBeats](https://github.com/sccn/iEEGLAB/wiki/8-Heartbeat-evoked-responses-ds004696): stereo-EEG with its ECG on to BrainBeats, HEP, HRSP and HRPC of every bipolar pair against surrogate heartbeats | ds004696 sub-07, resting stretch |
| [Entropy and aperiodic activity with ASCENT](https://github.com/sccn/iEEGLAB/wiki/9-Entropy-aperiodic-ASCENT-ds003848): fuzzy entropy and the aperiodic exponent of every contact in NREM and REM sleep of the same night | ds003848 RESP0521 and RESP0699, overnight ECoG |

The first two run on small extracts of public recordings that ship with the
plugin, at their native sampling rate (2048 Hz), each in one folder: the EEGLAB
`.set` file next to its BIDS sidecar files (`electrodes.tsv`, `channels.tsv`,
`events.tsv`). Each step also gives the numbers for the full recording,
downloaded from OpenNeuro.

| Folder | Data | Source |
|---|---|---|
| `tutorial/seeg` | sEEG, 17 contacts, 3 stimulation sites, 34 pulses, pial surfaces | OpenNeuro [ds004696](https://openneuro.org/datasets/ds004696) sub-02 (Ojeda Valencia et al., 2023) |
| `tutorial/ecog` | ECoG, 20 contacts, 3 stimulation sites, 30 pulses | OpenNeuro [ds004080](https://openneuro.org/datasets/ds004080) sub-ccepAgeUMCU02 (van Blooijs et al., 2023) |

[`ieeglab_tutorial.m`](https://github.com/sccn/iEEGLAB/blob/main/ieeglab_tutorial.m)
runs the analysis of both extracts in about a minute. Results repeat exactly
from run to run: the permutation tests and CARLA's bootstrap use a fixed random
seed.

## Quick start

The sEEG tutorial extract from the command line:

```matlab
eeglab
tut = fullfile(fileparts(which('eegplugin_ieeglab')), 'tutorial', 'seeg');
EEG = pop_loadset('filename', 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set', 'filepath', tut);
EEG = ieeglab_load(EEG, struct('event_field', 'electrical_stimulation_site'));
EEG = pop_ieeglab_surfaces(EEG, 'surf_files', ieeglab_brain_surfaces(EEG));
EEG = ieeglab_preprocess(EEG, struct('apply_blank', true, 'apply_notch', true, 'notch', [60 120 180], ...
    'apply_epoch', true, 'epoch_window', [-1000 1000], 'reject_trials', true, ...
    'remove_rare_cond', true, 'min_trials', 5, 'remove_no_coords', true, ...
    'remove_bad_channels', true, 'apply_baseline', true, 'baseline_period', [-500 -50]));
EEG = pop_ieeglab_reref(EEG, 'method', 'carla');
EEG = ieeglab_stats_subject(EEG, struct('run_n1', false, 'run_crp', true, 'run_matrix', true, 'matrix_source', 'crp'));
ieeglab_plot_crp(EEG, 'RA3-RA4', 'RA10');      % one site-contact pair
pop_ieeglab_ccep_matrix(EEG, 'response');      % connectivity matrix
pop_ieeglab_topoplot(EEG, 'in_degree');        % in-degree on the brain
ieeglab_export(EEG, 'results_seeg');
```

<p align="center">
  <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/TA8_crp_pair.png" width="80%" alt="CRP of one site-contact pair">
  <br>
  <em>CRP of RA10 for stimulation at RA3-RA4: the trials and their average up to the response duration (yellow), the trial-to-trial similarity, each trial with the fitted shape, and the fit per trial.</em>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/TA9_matrix_response.png" width="80%" alt="Connectivity matrix">
  <br>
  <em>Connectivity matrix: 3 stimulation sites (rows) by 14 contacts (columns).</em>
</p>

## Values on the brain

*Plot electrode values on brain*, and the band-power map of *Frequency
analysis*, draw one value per contact as FieldTrip's `ft_sourceplot` does
(Stolk et al., 2018). Grid and strip contacts (BIDS type ECOG) are painted on
the cortex: each vertex within 8 mm of a contact takes their average weighted by
1/distance (`cfg.method = 'surface'`, `'sphere_weighteddistance'`). Depth
contacts are clouds of points, their colour the value and their size its
magnitude (`cfg.method = 'cloud'`), with optional slices through the clouds.
*Display* in the *Plot electrode values on brain* window, or the `'style'` and
`'slice'` options of `ieeglab_topoplot`, choose another view, including the
coloured dots of earlier versions.

```matlab
pop_ieeglab_topoplot(EEG, 'in_degree', 'style', 'cloud', 'slice', '2d');   % clouds and two slices
```

<p align="center">
  <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/F5_timefreq_2.png" width="49%" alt="High-frequency activity painted on the cortex">
  <img src="https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/A10_brain.png" width="49%" alt="In-degree of sEEG contacts as clouds">
  <br>
  <em>Left: 70-150 Hz change of FieldTrip's tutorial participant, the 11 grid contacts that differ from baseline painted on the cortex. Right: in-degree of the full sEEG recording of ds004696 sub-02, one cloud per contact.</em>
</p>

## Re-referencing and frequency analysis

Both work on any iEEG dataset, with or without stimulation. *iEEG
re-referencing* offers what the data allow: on continuous data the common
average, ICA, bipolar and custom montages. On stimulation (CCEP) data, CARLA
and the lowest-variance subset are offered after segmentation, and the common
average and ICA wait for the epochs too, where each pulse's stimulated pair is
known and left out. *Preprocess iEEG data* does not re-reference: when it
removed a baseline, *iEEG re-referencing* removes it again afterwards, which for
CARLA and the common average gives the same result as re-referencing before the
baseline (`ieeglab_preprocess` with `apply_car`, for scripts). The
lowest-variance subset can choose other contacts after a baseline, and warns.
A bipolar montage also gives the same result before or after preprocessing,
except inside the blanked artifact window (its default interpolation is not
linear) and for the line-noise fit, which estimates the mains frequency from
all channels together.

Results computed on a dataset (CCEP statistics and matrix, spectra, contrasts,
phase, profile curves, ASCENT measures) describe its data as they were: every
iEEGLAB step that changes the data (reference, filter, blanking, resampling,
epochs, baseline, trials left out), from the menu or a script, removes them and
names them in the command window (unless `verbose` is off). Run the analysis
again. Removing contacts alone keeps them. EEGLAB's own steps (e.g. *Tools >
Re-reference the data*) leave them in the dataset, but iEEGLAB sees that the data
changed since: it no longer draws, exports or builds on them, and says so.

*Bipolar* in *iEEGLAB > iEEG re-referencing* subtracts from each contact the next
one on its lead (`RA1-RA2` = RA1 - RA2), as FieldTrip does for depth electrodes
(Stolk et al., 2018); A'1 is on lead A', not A. Bad contacts are not paired, a
missing contact leaves a gap, and on grids and strips two contacts farther
apart than twice their lead's median spacing are not paired (the end of one grid
row and the start of the next). Depth leads pair every consecutive contact, gaps
between groups of contacts included. On CCEP data a channel that uses a stimulated
contact counts as stimulated, whatever its name. A custom montage is a table,
one row per new channel: `positive` (a contact), `negative` (one contact,
several for a local average separated by spaces or commas, or `n/a`) and an
optional `name`, in a `.tsv` or `.csv` file; a FieldTrip montage (`labelold`,
`labelnew`, `tra`) also works.

*Laplacian* subtracts from each contact the mean of its two neighbours on its lead
(`RA2` = RA2 - (RA1 + RA3)/2), the Laplacian reference of stereo-EEG (Li et al.,
2018). The channel keeps the contact's name and position. Neighbours follow the
same rules as bipolar pairs (no bad contact, no gap across a grid row); a
contact with one neighbour, at the end of a lead, subtracts that one
(`'ends', 'drop'` leaves it out). On a grid the neighbours are those of the
numbering, along a row: for a two-dimensional grid Laplacian, give a custom
montage.

*iEEGLAB > Frequency analysis* gives the power spectrum of each contact
(continuous or epoched data), or, on epoched data, time-frequency power against
a baseline and the power of a band over time and on the brain. The defaults
follow FieldTrip's intracranial tutorial: Hann windows of 0.2 s, 5 to 200 Hz,
high-frequency activity 70-150 Hz. Only windows that lie entirely inside the
baseline are used for it. On CCEP data each contact's own stimulation epochs
are left out of its average, windows that contain the pulse are left out (grey),
and the spectrum uses only stretches away from the pulses (on epochs, the part
before the pulse). Windows that touch a NaN sample are left out.
From the menu it only draws figures: the dataset is not changed.
The box under the band tests each contact's band power in the band window
against its baseline (`ieeglab_band_stats`): per epoch and frequency, 10 log10
power averaged over the window minus over the baseline, then the mean over the
band's frequencies; a sign-flip permutation test over epochs (exact with few
epochs), FDR across contacts. The significant contacts are listed, starred, and
alone on the brain, coloured by the tested change.

```matlab
EEG_bip = pop_ieeglab_reref(EEG, 'method', 'bipolar');
EEG_lap = pop_ieeglab_reref(EEG, 'method', 'laplacian');
EEG_cus = pop_ieeglab_reref(EEG, 'method', 'montage', 'montage', 'my_montage.tsv');
EEG     = pop_ieeglab_spectral(EEG, 'type', 'spectrum');
EEG     = pop_ieeglab_spectral(EEG, 'type', 'timefreq', 'band', [70 150], ...
              'baseline', [-500 -100], 'norm', 'relchange');
ieeglab_plot_spectral(EEG, EEG.ieeglab.spectral, 'channel', 'RA10');
EEG     = pop_ieeglab_spectral(EEG, 'type', 'timefreq', 'band_window', [100 500], 'stats', true);
EEG.ieeglab.spectral.stats                     % one row per contact: band_db, t, p, p_adj, significant
```

## Basis profile curves and phase consistency

*Basis profile curves* (Miller et al., 2021) take every stimulation site's trials
at one recording channel and find the few response shapes they share. The
trials are projected on one another; a t-value per pair of sites makes a
significance matrix; non-negative matrix factorization clusters the sites, with
fewer components until their overlap is low enough; and each cluster's curve is the
first principal direction of its trials. Each trial and site gets a projection
weight, a signal-to-noise and the variance the curve explains. Window,
baseline and overlap rule are those of the authors' code
(MultimodalNeuroimagingLab/bpc_jupyter): 15 to 1000 ms, each trial's mean over
-500 to -50 ms subtracted, the sum of the components' overlaps at most 1. That
sum cannot exceed 1 with two components, so this rule gives at least 2 curves,
even when every site evokes the same shape (a warning says so); `'overlap',
'max'`, the rule written in the paper (largest overlap below 0.5), can give 1. The
factorization starts from random numbers (the best of 20 starts is kept) and runs
to a tolerance of 1e-6, ten times smaller than in the authors' code: with theirs,
a site at the border of two clusters can change cluster with the `'seed'`.

*Phase consistency* measures how well the trials' phases agree
at each contact, frequency and time: inter-trial phase coherence, also after
the average response is subtracted from each trial, and the pairwise phase
consistency (Vinck et al., 2010), whose expected value does not depend on the number of
trials. The test asks whether phase consistency rises after the event: each
window time is paired with the baseline time a fixed lag before it, the same lag
at every frequency, and a permutation swaps each trial's window and baseline
(false discovery rate over contacts, 10,000 permutations). The same test on band
power says whether power changes too. Window times without a baseline partner are left out, so use
epochs with a baseline about as long as the window plus one analysis window (3
cycles: 750 ms at 4 Hz). A phase reset aligns
the phases without raising power, a response added to the ongoing activity raises
both (Sauseng et al., 2007). Contacts where phase consistency rises and power
changes in neither direction are marked `phase_only`: compatible with a phase reset, not proof of one, because a
response too weak, or trials too few, for its power to be detected looks the
same. The test assumes that the ongoing activity has the same spectrum before and
after the event: when a strong rhythm stops at the event, it gives more false
positives, so read phase consistency with the power change. On stimulation data
choose one site; its contacts are not tested.

```matlab
EEG = pop_ieeglab_bpc(EEG, 'channel', 'RA7');                 % figure: ieeglab_plot_bpc
EEG.ieeglab.bpc.per_site                                      % site, cluster, alpha, snr, p, explained
EEG = pop_ieeglab_phase(EEG, 'condition', 'RA2-RA3', 'band', [4 12], 'window', [100 500]);
EEG.ieeglab.phase.phase_only                                  % per contact: phase consistency rises, power does not
```

## Condition contrasts

For task experiments: are the responses to two conditions different, and where?
Each contact is tested, as ERPs are compared at each scalp electrode. The measure
is the evoked response, the power of a band over time (70-150 Hz by default), or
time-frequency power; for power, each trial's own baseline (in dB) is removed.
Trials are the unit, so the answer is about one participant's contacts. At every
time (and frequency) Welch's t compares two conditions, Welch's F more; each is
given as the z with the same p on its own degrees of freedom. The trials'
condition labels are then shuffled, the same way for every contact
(Maris & Oostenveld, 2007). Within a contact, clusters of neighbouring times (and
frequencies) or the maximum statistic hold the chance of any false result at
alpha; over contacts, the false discovery rate. A cluster says that the
conditions differ, not exactly when (Sassenhagen & Draschkow, 2019).

Conditions that carry a number (the gap between two images, a contrast level) can
be tested for a trend instead (`'values'`): the slope of the data on that number,
over trials, as a linear contrast of the condition means with Welch's (1947)
variance and degrees of freedom. `'correct_time', 'mean'` tests each trial's mean
over the window once, as the mean amplitude of an ERP component.

Unequal trial counts are fine: every trial is used. With the pooled variance (the
t of FieldTrip's `indepsamplesT`, `'variance', 'pooled'`), a permutation test is
off its level when the counts and the variances both differ; with Welch's
statistic as z it stays at it (`validation/simulate_contrast_null.m`). With few
trials, all label assignments are used and contacts that could not reach
significance are marked. Conditions must come in random order: a warning says
when they come in blocks.

```matlab
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*'}, 'measure', 'band', 'baseline', [-300 0]);
EEG.ieeglab.contrast.contacts                                 % p, significant, the strongest cluster's times
EEG.ieeglab.contrast.clusters                                 % every cluster: times, frequencies, mass, p
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'face', {'house', 'tool'}}, 'measure', 'timefreq', 'freqs', 4:2:150);
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'*-TWOPULSE-1', '*-TWOPULSE-3', '*-TWOPULSE-6'}, 'values', log2([17 67 533]), ...
    'measure', 'band', 'window', [0 1200], 'correct_time', 'mean', 'tail', 'positive');   % does the response grow with the gap?
```

## Heartbeat-evoked responses with BrainBeats

iEEGLAB datasets go on to other EEGLAB plugins. [BrainBeats](https://github.com/amisepa/BrainBeats)
(Cannard et al., 2024) recognizes them as intracranial and computes, at every
contact, the heartbeat-evoked potential (HEP), the power locked to the
heartbeats with the HEP subtracted (HRSP) and the phase consistency across
heartbeats (HRPC), each against surrogate heartbeats, family-wise over contacts
and latencies, and tests whether the heartbeat-locked activity is a phase reset
of ongoing activity or an added wave (Park et al., 2018). The import keeps the
ECG and PPG channels aside (`EEG.ieeglab.heart`), out of the preprocessing and
montages, and BrainBeats puts them back (`ieeglab_add_heart` does it for other
plugins). Do it before cutting any stretch out of the data: `ieeglab_add_heart`
refuses a cut dataset, whose heartbeats would be shifted. Run BrainBeats without
its scalp-EEG cleaning; the
[tutorial](https://github.com/sccn/iEEGLAB/wiki/8-Heartbeat-evoked-responses-ds004696)
gives every step. A heartbeat-locked response at a contact may still be the QRS
complex (near 0 ms, following the ECG) or arterial pulsation (local, starting
before the R-peak): the tutorial shows how to check.

```matlab
HEP = brainbeats_process(EEG, 'analysis', 'hep', 'heart_signal', 'ecg', 'heart_channels', EEG.ieeglab.heart.labels(1), ...
    'clean_eeg', false, 'hep_surrogates', 100);
HEP.brainbeats.surrogate.hep.p_tmax                           % contacts x latencies, family-wise p
HEP.brainbeats.phase_power.class                              % phase reset, additive evoked, mixed, unclear
```

## Entropy and aperiodic activity with ASCENT

*iEEGLAB > Entropy and aperiodic activity (ASCENT)* computes one value per
contact with the ASCENT plugin (Cannard & Delorme, 2026): fuzzy entropy (the
default), sample entropy, Higuchi or box-counting fractal dimension, or the
aperiodic fit of the power spectrum. When ASCENT is missing or older than 2.2,
the menu offers to install it from EEGLAB's extension manager. Bad and flat
contacts are left out, no scalp map is drawn, and the dataset on disk is not
rewritten. The aperiodic fit is a knee model from 1 to 45 Hz by default, as
intracranial spectra bend at a knee (Gao et al., 2020);
`'aperiodicmode', 'fixed', 'freqrange', [30 45]` gives the 30 to 45 Hz exponent
of Lendner et al. (2020). Entropy and fractal values depend on the sampling rate
and the data length: compare contacts, states or participants at the same rate
and duration, after line-noise removal. With a tolerance set as a fraction of
each epoch's standard deviation, entropy follows the shape of the spectrum: in
overnight ECoG (ds003848), entropy was higher and the exponent flatter in REM
than in NREM sleep, and across contacts the change in entropy followed the
change in the share of power above 20 Hz (`validation/ascent_ds003848.m`;
[tutorial](https://github.com/sccn/iEEGLAB/wiki/9-Entropy-aperiodic-ASCENT-ds003848)).

```matlab
EEG = pop_ieeglab_ascent(EEG, 'measure', 'FuzzEn');          % one value per contact
EEG = pop_ieeglab_ascent(EEG, 'measure', 'Aperiodic');       % knee fit, 1-45 Hz
EEG.ieeglab.ascent.Aperiodic.exponent                         % also .offset, .knee_hz, .r_squared
ieeglab_plot_ascent(EEG, 'FuzzEn');                           % on the brain, or bars by lead
```

## Validation

```matlab
results = runtests('tests');   % no figures or dialogs
```

CARLA and CRP are checked against the published implementations
(`tests/test_carla_vs_reference.m`, `tests/test_crp_vs_python.m`).

The scripts in `validation/` compare iEEGLAB with other tools and with the
authors' code on public data, some from the raw recording and some on the same
input. Each one's help says which, and what to download. The folder is not on
the path: `addpath(fullfile(fileparts(which('eegplugin_ieeglab')), 'validation'))`.

| Script | Against | Data |
|---|---|---|
| `validate_fieldtrip_uci29` | FieldTrip's intracranial tutorial (Stolk et al., 2018): re-referencing, time-frequency power, high-frequency activity | SubjectUCI29 |
| `validate_crp_scripts` | The CRP authors' code (Miller et al., 2023) | their sample data (OSF) |
| `validate_erdetect_ds004080` | ER-detect (van den Boom et al., 2025), N1 | ds004080, one run (sub-ccepAgeUMCU02) |
| `validate_icaref_michelmann` | The ICA re-referencing authors' script (Michelmann et al., 2018) | SubjectUCI29 depth leads, and simulated data |
| `validate_car_huang_ds004977` | The CARLA authors' common average (Huang et al., 2024) | ds004977 sub-1 run-02 (public samples: site RMO8-RMO9 only) |
| `validate_bpc_authors` (`.m`, then `.py`) | The basis profile curve authors' Python code (Miller et al., 2021): its functions and the steps of its notebook, on the same trials. At three channels of ds004696 sub-02: significance matrix within 1e-14, the same curves (r = 1.0000), sites per curve and signal-to-noise (within 1e-13) for every seed of the authors' code when it runs to iEEGLAB's convergence (tolerance 1e-7); at their 1e-5, one or two sites at the border of two clusters move between seeds | any CCEP dataset |
| `validate_laplacian_phase_uci29` | FieldTrip's Laplacian montage (same values); for phase consistency, a direct computation from the definitions (within 2e-14) and EEGLAB's inter-trial coherence (r at least 0.998) | SubjectUCI29 depth leads |
| `validate_contrast_ds004194`, `simulate_contrast_null` | FieldTrip's cluster statistics (`ft_timelockstatistics`, `ft_freqstatistics`, `indepsamplesT`) on the same trials: t within 3e-14, all 3,311 clusters with the same points and mass; from the raw files with FieldTrip's own pipeline, r = 0.98 to 0.999. Without any difference (1/f noise, 12 to 400 trials per condition, unequal variances): 4.1% to 5.8% of contacts significant at 0.05 | ds004194 sub-p12 (faces against buildings and against the other categories), and simulated data |
| `compare_brands_ds004194` | The category-selective contacts published by Brands et al. (2024), each category tested against the other five: iEEGLAB finds 10 of their 36 contacts (d′ ≥ 0.5) and 5 of their 8 (d′ ≥ 1) selective for the same category, more with more trials (7 of 17 at 72 trials per category, 0 of 11 at 24); their selectivity is measured on the averaged response, not over trials ([Condition contrasts](https://github.com/sccn/iEEGLAB/wiki/7-Condition-contrasts-ds004194)) | ds004194 sub-p11 to sub-p14 and the authors' derivatives |
| `adaptation_brands_ds004194` | Adaptation to a repeated image (Brands et al., 2024), with the trend test over conditions: the response to the second image grows with the gap at 20 of 25 responsive contacts of sub-p14 and 6 of 60 elsewhere; none passes on the same test where nothing depends on the gap; recovery grows with the gap in V1 to V3, VOTC and LOTC, as published; the published differences between areas are differences between participants here ([Condition contrasts](https://github.com/sccn/iEEGLAB/wiki/7-Condition-contrasts-ds004194)) | ds004194 sub-p11 to sub-p14 and the authors' derivatives |
| `hep_brainbeats_ds004696` | Heartbeat-evoked responses with BrainBeats on the resting stretch: the family-wise pairs, their regions, the HEP before the R-peak, the correlation with the ECG, phase consistency with and without the HEP, phase reset or added wave, the threshold without clipping, and time-shifted heartbeat trains for the false-positive rate (none of 200 with a family-wise point) ([Heartbeat-evoked responses](https://github.com/sccn/iEEGLAB/wiki/8-Heartbeat-evoked-responses-ds004696)) | ds004696 sub-07 and sub-01 |
| `ascent_ds003848` | Sleep stages with ASCENT: 10 NREM and 10 REM epochs of 30 s per participant, common average. Fuzzy entropy higher and the knee-fit exponent flatter in REM at most contacts; on the median over contacts, every REM epoch apart from every NREM epoch in both participants; the 30 to 45 Hz exponent in one participant only. Each stage is one stretch of the night, so stage and time of night are not separated | ds003848 RESP0521 and RESP0699 (overnight ECoG) |
| `validate_carla_huang_ds004977` | The CARLA authors' code (Huang et al., 2024), on the site of their Figure 5 | ds004977 sub-1 run-02, site RMO8-RMO9 |
| `compare_references_ds004696`, `matched_pipeline_ds004696`, `split_half_effects_ds004696` | The published CRP of ds004696 sub-02 (Ojeda Valencia et al., 2023), with each re-referencing scheme and with the paper's own settings ([Re-referencing compared](https://github.com/sccn/iEEGLAB/wiki/4-Re-referencing-compared)) | ds004696 sub-02 |

`run_validations` runs `validate_fieldtrip_uci29`,
`validate_laplacian_phase_uci29`, `validate_crp_scripts`,
`validate_erdetect_ds004080`, `validate_icaref_michelmann`, `validate_contrast_ds004194` and
`validate_carla_huang_ds004977` on the data given and writes what they return
to one folder. The figures are drawn in Python (NumPy, SciPy, Matplotlib):
`validation/figures/figures_validations.py` for FieldTrip, CRP, N1 and CARLA,
from the folder of `run_validations`, and
`validation/figures/figures_rereferencing.py` for the re-referencing schemes
and the effect sizes' confidence intervals, from the output folder of
`compare_references_ds004696`. Each script's first lines say what it reads.

## Version history

Changes in each version: [CHANGELOG.md](https://github.com/sccn/iEEGLAB/blob/main/CHANGELOG.md).
Releases: [github.com/sccn/iEEGLAB/releases](https://github.com/sccn/iEEGLAB/releases).

## Citing

Please cite iEEGLAB ([CITATION.cff](https://github.com/sccn/iEEGLAB/blob/main/CITATION.cff))
and the methods you use; each method prints its reference when it runs. Much of
the CCEP methodology comes from Dora Hermes and the Multimodal Neuroimaging Lab
([github.com/MultimodalNeuroimagingLab](https://github.com/MultimodalNeuroimagingLab)).

- Cannard, C., Wahbeh, H., & Delorme, A. (2024). BrainBeats as an open-source EEGLAB plugin to jointly analyze EEG and cardiovascular signals. *Journal of Visualized Experiments*, (206), e65829. https://doi.org/10.3791/65829
- Cannard, C., & Delorme, A. (2026). Introducing the "ASCENT" EEGLAB plugin: Aperiodic signal complexity estimation for neurophysiological time series. *Entropy, 28*(12), 1301. https://doi.org/10.3390/e28121301
- de Cheveigné, A. (2020). ZapLine: A simple and effective method to remove power line artifacts. *NeuroImage, 207*, 116356.
- Gao, R., van den Brink, R. L., Pfeffer, T., & Voytek, B. (2020). Neuronal timescales are functionally dynamic and shaped by cortical microarchitecture. *eLife, 9*, e61277.
- Huang, H., Ojeda Valencia, G., Gregg, N. M., Osman, G. M., Montoya, M. N., Worrell, G. A., Miller, K. J., & Hermes, D. (2024). CARLA: Adjusted common average referencing for cortico-cortical evoked potential data. *Journal of Neuroscience Methods, 407*, 110153.
- Klug, M., & Kloosterman, N. A. (2022). Zapline-plus: A Zapline extension for automatic and adaptive removal of frequency-specific noise artifacts in M/EEG. *Human Brain Mapping, 43*(9), 2743-2758.
- Lendner, J. D., Helfrich, R. F., Mander, B. A., Romundstad, L., Lin, J. J., Walker, M. P., Larsson, P. G., & Knight, R. T. (2020). An electrophysiological marker of arousal level in humans. *eLife, 9*, e55092.
- Li, G., Jiang, S., Paraskevopoulou, S. E., Wang, M., Xu, Y., Wu, Z., Chen, L., Zhang, D., & Schalk, G. (2018). Optimal referencing for stereo-electroencephalographic (SEEG) recordings. *NeuroImage, 183*, 327-335.
- Michelmann, S., Treder, M. S., Griffiths, B., Kerrén, C., Roux, F., Wimber, M., Rollings, D., Sawlani, V., Chelvarajah, R., Gollwitzer, S., Kreiselmeyer, G., Hamer, H., Bowman, H., Staresina, B., & Hanslmayr, S. (2018). Data-driven re-referencing of intracranial EEG based on independent component analysis (ICA). *Journal of Neuroscience Methods, 307*, 125-137.
- Miller, K. J., Müller, K.-R., & Hermes, D. (2021). Basis profile curve identification to understand electrical stimulation effects in human brain networks. *PLOS Computational Biology, 17*(9), e1008710.
- Miller, K. J., Müller, K.-R., Ojeda Valencia, G., Huang, H., Gregg, N. M., Worrell, G. A., & Hermes, D. (2023). Canonical response parameterization: Quantifying the structure of responses to single-pulse intracranial electrical brain stimulation. *PLOS Computational Biology, 19*(5), e1011105.
- Maris, E., & Oostenveld, R. (2007). Nonparametric statistical testing of EEG- and MEG-data. *Journal of Neuroscience Methods, 164*(1), 177-190.
- Ojeda Valencia, G., Gregg, N. M., Huang, H., Lundstrom, B. N., Brinkmann, B. H., Pal Attia, T., Van Gompel, J. J., Bernstein, M. A., In, M.-H., Huston, J., III, Worrell, G. A., Miller, K. J., & Hermes, D. (2023). Signatures of electrical stimulation driven network interactions in the human limbic system. *Journal of Neuroscience, 43*(39), 6697-6711.
- Park, H.-D., Bernasconi, F., Salomon, R., Tallon-Baudry, C., Spinelli, L., Seeck, M., Schaller, K., & Blanke, O. (2018). Neural sources and underlying mechanisms of neural responses to heartbeats, and their role in bodily self-consciousness: An intracranial EEG study. *Cerebral Cortex, 28*(7), 2351-2364. https://doi.org/10.1093/cercor/bhx136
- Sassenhagen, J., & Draschkow, D. (2019). Cluster-based permutation tests of MEG/EEG data do not establish significance of effect latency or location. *Psychophysiology, 56*(6), e13335.
- Sauseng, P., Klimesch, W., Gruber, W. R., Hanslmayr, S., Freunberger, R., & Doppelmayr, M. (2007). Are event-related potential components generated by phase resetting of brain oscillations? A critical discussion. *Neuroscience, 146*(4), 1435-1444.
- Stolk, A., Griffin, S., van der Meij, R., Dewar, C., Saez, I., Lin, J. J., Piantoni, G., Schoffelen, J.-M., Knight, R. T., & Oostenveld, R. (2018). Integrated analysis of anatomical and electrophysiological human intracranial data. *Nature Protocols, 13*(7), 1699-1723.
- van Blooijs, D., Leijten, F. S. S., van Rijen, P. C., Meijer, H. G. E., & Huiskamp, G. J. M. (2018). Evoked directional network characteristics of epileptogenic tissue derived from single pulse electrical stimulation. *Human Brain Mapping, 39*(11), 4611-4622.
- van Blooijs, D., van den Boom, M. A., van der Aar, J. F., Huiskamp, G. M., Castegnaro, G., Demuru, M., Zweiphenning, W. J. E. M., van Eijsden, P., Miller, K. J., Leijten, F. S. S., & Hermes, D. (2023). Developmental trajectory of transmission speed in the human brain. *Nature Neuroscience, 26*(4), 537-541.
- van den Boom, M. A., Gregg, N. M., Ojeda Valencia, G., Lundstrom, B. N., Miller, K. J., van Blooijs, D., Huiskamp, G. J. M., Leijten, F. S. S., Worrell, G. A., & Hermes, D. (2025). ER-detect: A pipeline for robust detection of early evoked responses in BIDS-iEEG electrical stimulation data. *Journal of Neuroscience Methods, 418*, 110389.
- Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. A. (2010). The pairwise phase consistency: A bias-free measure of rhythmic neuronal synchronization. *NeuroImage, 51*(1), 112-122.

## License

GPL-3.0-or-later. See [LICENSE](https://github.com/sccn/iEEGLAB/blob/main/LICENSE).
