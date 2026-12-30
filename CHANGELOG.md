# Changelog

## Unreleased

### Added

- **Brain surfaces from the T1 MRI with FreeSurfer** (`ieeglab_freesurfer`,
  menu *Build brain surfaces from the T1 MRI (FreeSurfer)*; #7): for a dataset
  that shares a participant's T1 but no pial surfaces. FreeSurfer's `recon-all`
  runs in the background, on Windows inside WSL, and the surfaces are copied
  where *Choose brain surfaces* finds them. The MRI is not re-centred, so the
  surfaces stay in the space of its coordinates; files already there are never
  replaced; two runs never work on the same MRI; a run that was stopped starts
  again where it can. FreeSurfer
  and its free license have to be installed.
- **Heart channels kept for heart-brain analyses** (`ieeglab_import`
  `'heart'`, default on; `ieeglab_add_heart`): the ECG, EKG and PPG channels of
  a recording are read with the contacts and kept aside, unfiltered at the
  recording's rate, in `EEG.ieeglab.heart`, so that no step (bad channels,
  filters, common average, montages, statistics) treats them as contacts.
  BrainBeats puts them back by itself; `ieeglab_add_heart` does it for other
  plugins, resampled to the dataset's rate. It refuses data with a stretch cut
  out since the import, after which every heartbeat would be late by the length
  of the cut (#21); breaks of the recording itself are not taken for cuts. When
  the place of the heartbeats cannot be told, it stops and asks to import again
  and add the heart channels first. `ieeglab_load`
  keeps every break of `events.tsv`, and `ieeglab_import` those that EEGLAB's
  reader returns for an EDF+ file: breaks without a duration at the start of the
  list were deleted one by one by `eeg_checkset`. The resampler then no longer worked between them, and epochs
  across them were kept. The ECG no longer has to be set
  aside by script before the preprocessing and put back after the montage.
- **Entropy and aperiodic activity with ASCENT** (`ieeglab_ascent`,
  menu *Entropy and aperiodic activity (ASCENT)*): fuzzy or sample entropy,
  Higuchi or box-counting fractal dimension, or the aperiodic fit of each
  contact, computed by the ASCENT plugin (Cannard & Delorme, 2026), which the
  menu offers to install from the extension manager when it is missing. Bad and
  flat contacts are left out; the dataset on disk is never rewritten. The
  aperiodic fit defaults to a knee model from 1 to 45 Hz, as intracranial
  spectra bend at a knee (Miller et al., 2009; Gao et al., 2020), and returns
  the exponent, the offset, the knee frequency, its timescale
  (1 / (2 pi f_knee)) and the fit's r². The values are drawn on the brain, or
  as bars grouped by lead without coordinates (`ieeglab_plot_ascent`).
  `validation/ascent_ds003848.m` compares NREM and REM sleep in overnight ECoG
  (ds003848, two participants): fuzzy entropy, the knee-fit exponent and the
  30 to 45 Hz exponent per contact and per epoch, tested on epochs. Tutorial page
  [9-Entropy-aperiodic-ASCENT-ds003848](https://github.com/sccn/iEEGLAB/wiki/9-Entropy-aperiodic-ASCENT-ds003848).

- **Heartbeat-evoked responses with BrainBeats**: tutorial page
  [8-Heartbeat-evoked-responses-ds004696](https://github.com/sccn/iEEGLAB/wiki/8-Heartbeat-evoked-responses-ds004696)
  and `validation/hep_brainbeats_ds004696.m`. The ECG is imported with the
  contacts, set aside during their preprocessing and bipolar montage, and put
  back for BrainBeats (17 Dec 2026 or later), which analyses iEEGLAB datasets
  contact by contact (HEP, HRSP and HRPC against surrogate heartbeats). On
  ds004696 sub-07 at rest: three of 168 pairs differ from the surrogates, two of
  them on one lead with opposite polarities; their checks (QRS complex,
  pulsation, phase) are in the tutorial.

- **Condition contrasts** (`ieeglab_contrast`): two or more conditions of a task
  compared at every contact, as ERPs are compared on the scalp: the evoked
  response, the power of a band over time (70-150 Hz by default), or
  time-frequency power, each trial's baseline removed. Trials are the unit:
  their condition labels are shuffled, the same way for every contact
  (Maris & Oostenveld, 2007). The statistic is Welch's t (two conditions) or
  Welch's F (more), each as the z with the same p on its own degrees of freedom,
  so that unequal trial counts and unequal variances keep the test at its
  level; `'variance', 'pooled'` gives FieldTrip's t and F. Within a contact,
  clusters over time (and frequency) or the maximum statistic; over contacts,
  the false discovery rate, and the clusters of the contacts kept are judged at
  the matching level (Benjamini & Bogomolov, 2014). Conditions are event types,
  patterns (`'FACES*'`) or pools of types. A trend over conditions
  (`'values'`, one number per condition, such as the gap between two images):
  the least-squares slope over trials, tested as a linear contrast of the
  condition means with Welch's (1947) variance and degrees of freedom.
  `'correct_time', 'mean'`: one test of each trial's mean over the window.
  Every label assignment is used when
  there are few; contacts that cannot reach significance with their trials are
  marked; conditions recorded in blocks give a warning. Bad contacts, and on
  CCEP data the stimulated ones, are not tested. Menu *Compare conditions*
  (`pop_ieeglab_contrast`), with a figure (`ieeglab_plot_contrast`): the
  conditions at one contact with the significant clusters, every contact over
  time, time-frequency maps of each condition and of their difference, and the
  difference on the brain. *Export results* writes the contacts and clusters
  tables.
- `ieeglab_spectral(..., 'channels', idx)`: the time-frequency transform of some
  contacts only.

- **Laplacian re-referencing** (`ieeglab_montage(EEG, 'laplacian')`,
  `pop_ieeglab_reref(EEG, 'method', 'laplacian')`): each contact minus the
  mean of its neighbours on its lead (RA2 - (RA1 + RA3)/2), as the Laplacian
  of stereo-EEG (Li et al., 2018). The channel keeps the contact's name and
  position. Bad contacts are no neighbours; a contact with one neighbour (the
  ends of a lead) subtracts it, or is left out with `'ends', 'drop'`. On grids
  and strips the end of a row is no neighbour (`'spacing_factor'`, as for
  bipolar). A stimulated contact reaches every channel that uses it.
- **Phase consistency across trials** (`ieeglab_phase`): inter-trial phase
  coherence (total, and with the average response removed) and pairwise phase
  consistency (Vinck et al., 2010) per contact, frequency and time, with the
  time-frequency transform of `ieeglab_spectral`. A permutation test that
  swaps each trial's window and baseline phases, paired at one lag for every
  time and frequency, tests a rise of phase consistency, with the false
  discovery rate over contacts (10,000 permutations); the same test on band
  power says whether power changes too. Contacts where phase consistency rises
  and power changes in neither direction are marked (`phase_only`): compatible with a phase reset, or with an added response too
  weak for its power to be detected.
  Stimulation data are tested per stimulation site, without its contacts.
  Menu *Phase consistency across trials (ITPC)* (`pop_ieeglab_phase`), with
  a figure (`ieeglab_plot_phase`): coherence and induced coherence of one
  contact over time and frequency, power, and every contact's change of phase
  consistency against its change of power.
- **Basis profile curves** (`ieeglab_bpc`, Miller et al., 2021): at one
  recording channel, the few response shapes that stimulation of different
  sites evokes, and which sites evoke each. Single-trial cross-projections give
  a significance matrix of the sites; non-negative matrix factorization, with
  the number of components reduced until their overlap is low enough, clusters the
  sites; the first principal direction of each cluster's trials is its curve.
  Each trial's projection weight, noise, signal-to-noise and explained variance
  are returned, per trial and per site, with a t-test of each site's
  signal-to-noise. Trials that stimulate the channel itself are left out. The
  defaults follow the authors' code (MultimodalNeuroimagingLab/bpc_jupyter):
  15 to 1000 ms, each trial's mean over -500 to -50 ms subtracted, fewer
  components until the sum of their overlaps is at most 1 (`'overlap', 'max'`
  gives the rule the paper writes: largest overlap below 0.5); two differ: the
  factorization runs to a tolerance of 1e-6 instead of 1e-5, so that the sites
  at the border of two clusters no longer change cluster with the random seed,
  and a site needs at least 5 trials. Menu *Basis
  profile curves of one channel (CCEP)* (`pop_ieeglab_bpc`), with a figure
  (`ieeglab_plot_bpc`): the significance matrix, the curves, each site's
  signal-to-noise, and the sites in 3D coloured by curve.
- `validation/validate_bpc_authors.m` and `.py`: basis profile curves against
  the authors' code, on the same trials.
- `validation/validate_laplacian_phase_uci29.m`: the Laplacian against FieldTrip's
  montage; phase consistency against its definitions and EEGLAB's inter-trial
  coherence.
- Laplacian, basis profile curves and phase consistency print their reference.

### Changed

- **ICA re-referencing fits on a 1 Hz high-passed copy** (`ieeglab_icaref`,
  `pop_ieeglab_reref`), as the authors' script (Michelmann et al., 2018) and the
  usual practice for ICA; the unmixing is applied to the unfiltered data, which
  stay unfiltered. On epochs, each epoch's fit window is filtered on its own,
  so the stimulation never enters the filter. New option `'fit_highpass'`
  (Hz; default 1, 0 for none). The filter, `ieeglab_highpass`, has the design
  of FieldTrip's default high-pass (Butterworth, order 6, two-pass), built as
  second-order sections with no toolbox: FieldTrip's own form of it is unstable
  at 1 Hz on data sampled at 5000 Hz, and ill-conditioned at 2048 Hz. The edges
  are handled differently: each row is padded with its mirror image over three
  periods of the cutoff, where FieldTrip (filtfilt) pads a few samples, so on
  short epochs the two differ near the ends.

### Fixed

- **A second participant's export replaced the first one's** (`ieeglab_export`;
  #19): both were named `iEEGLAB_epochs`. EEGLAB empties the file name and
  folder of a dataset kept as new, and only these were read. A dataset now
  remembers its recording (`ieeglab_recording`, `EEG.ieeglab.recording`), and
  files are named after it (`sub-02_ses-ieeg01_task-ccep_run-01_...`); a dataset
  the user renamed or saved keeps that name behind its recording's or its
  participant's. Files of the same name that come from another recording
  are not replaced: `_2` is added. Recordings whose file is not known, such as
  EEGLAB's EDF imports, files opened by name without their folder, and merged runs
  are told apart by their data, and one file saved over by the next participant by
  what the file holds (#22). The JSON and MAT files and the
  channels TSV (new column `recording_id`) say which recording they come from;
  files that do not (iEEGLAB 1.3.1 or older) are kept, and `_2` is added.
  Replaced files are listed. FieldTrip imports too. Epoched datasets
  are named after theirs instead of all `iEEGLAB epochs`.
- **Brain surfaces of a dataset kept as new** (`ieeglab_brain_surfaces`; #14)
  were not found next to the recording, and the surfaces remembered for one
  participant could be offered for another, also when several participants share
  a folder. For the same reason the line noise
  removal proposed 60 Hz for recordings at 50 Hz, and the sidecar files were not
  found again.
- **A window for a new dataset after figures** (#15): *Frequency analysis* and
  *Visualize electrodes* only draw, and no longer ask to name a new dataset.
- **List of recordings cut on the wrong side** (`pop_ieeglab_import`; #16): with
  a folder ending in a separator or given as a relative path, the list showed
  part of the folder or lost the participant. A recording imported with a
  relative path keeps its sidecar files when MATLAB's folder changes.
- Tutorials: 23 bipolar channels of ds004696 sub-02 span a gap of 7 to 14 mm,
  not 21 (#17); ICA with normalized weights removes a median of 20 µV, not 21 (#18).
- `validate_fieldtrip_uci29`, `validate_icaref_michelmann` and
  `validate_laplacian_phase_uci29` read the contact positions the tutorial
  lists, `SubjectUCI29_elec_acpc_fr.mat`, instead of `_f`, which it does not
  (#13). Only grid positions differ between the two files; the results do not
  change.
- EDF and BDF import (`ieeglab_import`) failed when only some channels were
  asked for: EEGLAB's EDF reader can ignore the channel list and
  return every signal, and on a subset it can take the last channel for a
  trigger channel and drop it. Every channel of a block is now read and the
  ones asked for kept. Labels with a recording-system prefix (`POL G1`, as in
  Nihon Kohden EDF files) now match `G1` in channels.tsv, so the channel types
  apply (before, every channel was read, ECG and DC channels included).

- **A recording without events to place stopped the load** (`ieeglab_load`; #29):
  when a single event was left, for example in the stretch read with
  `time_range`, and it had no value in the event column (a sleep stage where
  the column holds stimulation sites, as in OpenNeuro ds003848), the load ended
  with an error on array dimensions. The dataset now loads as continuous data,
  with its boundary events, and the command window says that no event was placed
  and how to choose another column. Asking for some types of events
  (`event_to_keep`) no longer stops the load when only boundary events are left.

- **Channels whose names differ by a leading zero** (`ieeglab_import`): when a
  recording names a contact G1 and its `channels.tsv` names it G01 (OpenNeuro
  ds004194), the contact was not found and was dropped without a word: 39 of
  91 channels were read, none of the grid. A label now takes the spelling of
  `channels.tsv` when only leading zeros differ and the match is unique, and the
  import says how many were renamed.

- **Bipolar montage with a lead of one contact** (`ieeglab_montage`): a lead left
  with a single usable contact stopped the montage with an indexing error; the
  contact is now listed as skipped. Two channels with the same lead and number
  (A1 and A01) now give an error that names them.
- **A blanked sample spread to every channel of a montage**
  (`ieeglab_apply_montage`): a NaN in one contact made the same samples NaN in
  every bipolar or custom channel. It now stays in the channels that use that
  contact.
- **Results of the old data stayed on the dataset after the data changed**
  (#24) and were drawn as current: after a common average, CARLA or ICA
  re-reference, and after any preprocessing step (CCEP statistics and matrix,
  spectra, contrasts, phase, profile curves, ASCENT measures). Every iEEGLAB step
  that changes the data, from the menu or a script, now removes them and names
  them in the command window, unless `verbose` is off (`ieeglab_clear_results`).
  Steps that are skipped or find their epochs, baseline or blanking already done,
  and removing contacts alone, keep them; an ASCENT map can still be drawn for the
  contacts that are left. After a step of EEGLAB itself
  (*Tools > Re-reference the data*, a filter, epochs rejected by hand), they are
  no longer drawn, exported or built upon, and a message says so
  (`ieeglab_check_results`). An ASCENT map takes each contact's value by its label:
  with contacts removed and others added, values went to the wrong contacts.

### Validation

- **ds004696: all eight participants.** The published decisions are read as the
  paper makes them (`ds004696_published`): the pairs whose contact and
  stimulation site lie in the paper's limbic areas, Benjamini-Yekutieli over
  these pairs. Only the trials at 4 and 6 mA are used, as in the paper
  (`ds004696_paper_events`). `figures_participants.py` summarises every
  participant (mean over participants, 95% t-interval).
- **Decisions without CRP's response duration** (`tfce_schemes_ds004696`):
  threshold-free cluster enhancement along time, exact sign-flip test per pair,
  Benjamini-Hochberg across the published pairs.

## 1.3.1 (2026-12-07)

### New

- **Values on the brain as in FieldTrip** (*Plot electrode values on brain*,
  `ieeglab_topoplot`, and the band-power map of *Frequency analysis*). Grid and
  strip contacts paint their values on the cortex: each vertex within 8 mm of a
  contact takes their average weighted by 1/distance, as `ft_sourceplot` with
  `cfg.method = 'surface'` and `cfg.interpmethod = 'sphere_weighteddistance'`
  (`ieeglab_surface_interp`); the rest of the cortex stays grey, and a contact
  farther than 8 mm from every vertex is drawn as a cloud, with a warning. Depth contacts
  are clouds of points, their colour the value and their size its magnitude, as
  `cfg.method = 'cloud'` (`ieeglab_cloud_points`), each with a small black dot
  at the contact so that values near zero stay visible, with optional slices through
  the clouds and the outline of the brain surfaces (`'slice', '2d'`,
  `ieeglab_mesh_slice`). The dialog's *Display* menu and the `'style'` option
  choose: automatic (the default), on the cortex, clouds, clouds with slices, or
  the coloured dots of earlier versions (`'style', 'dots'`).

### Fixed

- **Time-frequency figure**: each axes gets its colour map before its colour
  bar (a graphics warning on MATLAB R2024a, Apple Silicon).
- **CRP summary figure**: its title counts the pairs tested, as the
  connectivity matrix, without the pairs that cannot reach significance.
- **Re-referencing window**: after an ICA run with `'weights', 'raw'` (command
  line only), the window offers that weighting instead of switching to
  FieldTrip's.
- **Help > iEEGLAB documentation**: a git checkout opens the pages of the main
  branch; an installed release, those of its tag.
- **Bipolar montage**: depth leads (SEEG, DBS) pair every consecutive contact,
  as FieldTrip does; the distance check (`'spacing_factor'`) applies to grids
  and strips only. Depth leads often hold groups of contacts (3.5 mm apart within
  a group, 7-14 mm between groups), and a check at twice the median spacing
  dropped some of these pairs and kept others of the same size by rounding (on
  ds004696 sub-02: 157 channels, now 178).

### Documentation

- The sEEG page and the walkthrough show where each file sits in the BIDS
  folders, where the pial surfaces are, and what the *pop_newset* window asks
  (with the memory each copy of the full recording takes).
- Power spectrum steps show the 70-150 Hz power on the brain; bipolar steps give
  the contacts before the montage and those that have a neighbour; the README
  lists the heatmap menu.

## 1.3.0 (2026-11-16)

### New

- **Bipolar re-referencing** (*Bipolar* in *iEEG re-referencing*,
  `pop_ieeglab_reref(EEG, 'method', 'bipolar')`, `ieeglab_montage`,
  `ieeglab_apply_montage`). Each contact minus the next one on its lead
  (`RA1-RA2`), with the same pairs and weights as FieldTrip's bipolar montage
  per lead on the tutorial sEEG. A'1 is on lead A', not A (`ieeglab_lead_number`).
  Bad contacts are not paired, a missing contact leaves a gap, and with
  coordinates contacts farther apart than twice the lead's median spacing are
  not paired (grid row ends, `'spacing_factor'`; FieldTrip pairs them). Each new
  channel sits at the midpoint of its two contacts and lists its contacts
  (`chanlocs.contacts`), so stimulation sites resolve whatever its name. Works
  on continuous and epoched data.
- **Custom montages** (`'method', 'montage'`): a `.tsv`/`.csv` file or a table
  with columns `positive`, `negative` (one contact, several for a local average,
  or `n/a`; commas between labels that contain a space) and `name`, or a
  FieldTrip montage (`labelold`, `labelnew`, `tra`).
- **Frequency analysis** (*iEEGLAB > Frequency analysis*,
  `pop_ieeglab_spectral`, `ieeglab_spectral`, `ieeglab_plot_spectral`): the
  power spectrum of each contact (Welch, uV^2/Hz; continuous data skip
  discontinuities), and time-frequency power with Hann-tapered windows (fixed
  length or a number of cycles), normalized to a baseline (dB, relative change,
  ratio), with the power of a band (70-150 Hz by default) over time and on the
  brain. Only windows entirely inside the baseline are used for it. On CCEP data
  each contact's own stimulation epochs are left out of its average, windows
  that contain the pulse are left out (`'artifact_window'`, -5 to 15 ms), and
  the spectrum uses only segments away from the pulses (`'stim_exclude'`, -50
  to 1000 ms; on epochs the default window shrinks to the part before the
  pulse). Windows and segments that touch a NaN sample (artifact blanked with
  `'nan'`) are left out for that contact and epoch only. Band power of a
  spectrum is its integral over the band. The spectrum equals MATLAB's `pwelch`
  and time-frequency power equals FieldTrip's `mtmconvol` with a Hann taper, up
  to FieldTrip's constant scaling. From the menu it only draws: the dataset is
  not changed and no new dataset is proposed. The data are transformed once per
  block of epochs and reused for every frequency.
- **Documentation in EEGLAB's Help menu** (*Help > iEEGLAB documentation*, also
  at the bottom of the iEEGLAB menu): the README, one entry per tutorial page
  of `docs/` (titled by the page's heading, opened on GitHub at the installed
  release, so a page renamed later still opens for this version),
  the menu-by-menu walkthrough, the tutorial script, and the help of each
  menu's function.
- **Band-power statistics** (`ieeglab_band_stats`; *Frequency analysis*, box
  "Test each contact's band power ... against its baseline";
  `pop_ieeglab_spectral(..., 'stats', true)`). For each contact, epoch and
  frequency of the band, 10 log10 power averaged over a window minus over the
  baseline of the same epoch, then the mean over frequencies (so windows that
  grow at low frequencies cannot shift it); tested over epochs with a sign-flip
  permutation test (all sign patterns of a contact's epochs when they are few),
  corrected across contacts (FDR by default), optionally at every time of the
  window. On CCEP data each contact's own stimulation epochs are left out.
  Significant contacts are listed, starred in the band panel, and alone on the
  brain map, coloured by the tested change.
  `ieeglab_spectral(..., 'keeptrials', 'band')` keeps single-trial power of the
  band's frequencies only, which is what the test needs.
- **FieldTrip import** (*iEEGLAB > Import FieldTrip epochs (.mat)*,
  `ieeglab_import_fieldtrip`): epochs from `ft_preprocessing` and an electrode
  structure, positions matched by label and converted to mm, channel types from
  label patterns, one event per epoch at time 0 carrying its `trialinfo` row.
  The coordinate system (`elec.coordsys`) chooses the brain surfaces.
- **Validation scripts** (`validation/`): against FieldTrip's intracranial
  tutorial (re-referencing, time-frequency and high-frequency activity), the
  authors' CRP code on their sample data, ER-detect on one ds004080 run, the
  authors' ICA re-referencing script, and Huang et al.'s common average and
  CARLA on ds004977. `validate_carla_huang_ds004977` runs the authors' code on
  the site of their Figure 5, then `ieeglab_carla` on the same input, then
  iEEGLAB from the raw recording: all three keep the same 154 of 206 channels.
  `compare_references_ds004696` runs the analysis of Ojeda Valencia
  et al. (2023) on ds004696 sub-02 with each re-referencing scheme and compares
  each with the published CRP (the paper's decision: the t-test at the response
  duration with the Benjamini-Yekutieli correction over its pairs), with an
  effect size and its 95% confidence interval for every pair.
  `split_half_effects_ds004696` compares the schemes' effect sizes without
  favouring the paper's reference: pairs are selected with it on half of each
  site's trials and every scheme's effect size is measured on the other half.
  `matched_pipeline_ds004696` runs the same analysis with the paper's settings
  (no filtering, blanking or trial rejection, its reference before the
  baseline, its t-test and correction), which reproduces the published
  decisions on every pair, then changes one setting at a time to iEEGLAB's.
  `run_validations` runs the FieldTrip, CRP, ER-detect, ICA and CARLA
  validations on the data given and writes their outputs to one folder.
  The figures are drawn in Python (NumPy, SciPy, Matplotlib) by
  `validation/figures/figures_validations.py` from that folder (FieldTrip,
  with the high-frequency test on the participant's pial surface, CRP, N1 and
  CARLA) and `validation/figures/figures_rereferencing.py` from the output
  folder of `compare_references_ds004696` (the re-referencing schemes and the
  effect sizes' confidence intervals).
- **ICA re-referencing: `'decomposition'`** reuses the mixing and unmixing of an
  earlier run on the same data, so another weight scaling or `p_broad` can be
  tried without fitting ICA again.
- **Step-by-step page: tabs and an outline.** `iEEGLAB_GUI_walkthrough.html`
  has a tab for the CCEP steps (unchanged, ticks kept), one for FieldTrip's
  intracranial tutorial data, one comparing the re-referencing schemes on
  ds004696 sub-02 against the published result, and one for CARLA on its
  authors' recording (ds004977, as the tutorial page). On wide screens an
  outline on the side follows where you are.
- **N1: `'peak_from', 'zero'`** measures the peak from zero (the average as it
  is, each trial's baseline already removed), as ER-detect, instead of from the
  baseline median of the average (the default). The ER-detect-equivalent
  settings in the help now include it. The CCEP analysis passes it on
  (`ieeglab_stats_subject(EEG, struct(..., 'n1_peak_from', 'zero'))`).
- **Tutorial pages in Markdown** (`docs/`): the step-by-step page as one page
  per dataset (sEEG and ECoG CCEP, FieldTrip's tutorial data, re-referencing
  compared, and CARLA on ds004977, below), each step with its menu, what to
  expect (for the tutorial extract and the full recording where a page has
  both), the command line and screenshots. A
  workflow copies them to the repository's wiki at each change, for the EEGLAB
  website. The README follows the layout of the other EEGLAB plugin pages, with links to them, a
  quick start and images that also show outside GitHub.
- **Tutorial page for ds004977** (`docs/5-CARLA-ds004977.md`): CARLA through
  the menus with its authors' settings on the recording of their Figure 5
  (sub-1 run 2, site RMO8-RMO9: the same 154 of 206 channels), the curve of
  that figure from the command line, and the common average of all good
  channels for comparison.

### Changed

- **ICA re-referencing scales the weights as FieldTrip by default**
  (`'weights', 'fieldtrip'`), as the authors' script, and the re-referencing
  window offers the choice (*Weights scaled for that test*). The weights
  normalized per component (`'weights', 'normalized'`, the former default)
  counted far more components as broad: 46 of 56 on FieldTrip's tutorial depth
  leads (none with FieldTrip's scaling), and 70 of 198 on ds004696 sub-02 (6),
  where they made contacts without a published response respond. Scripts that
  pass `'weights', 'normalized'` get the former result. With fewer components
  than contacts (after a common average, for instance), the scaling uses the
  sphering matrix of the reduced data, so the test does not depend on the
  data's units there either.
- **The CRP window starts after 15 ms** (`t > 0.015 & t <= 1`), as the authors'
  code. Where a sample falls exactly on 15 ms (at 1000, 2000, 4800 or 5000 Hz,
  for instance), that sample is no longer in the window; at 2048 Hz nothing
  changes.
- **The warning on tests that cannot reach significance** no longer says
  "whatever the data": with a false discovery rate correction it depends on the
  other tests' p-values, so the same pair can become testable when many others
  respond. The band-power test's warning names contacts, not pairs.
- **The warning that contacts lie outside the brain surfaces** gave the median
  distance of every contact, which read as that of the contacts outside. It now
  gives the median of the contacts outside (also in
  `info.median_dist_outside_mm` of `ieeglab_check_coords`) and says that grid
  and strip contacts, which rest on the cortex, can lie a few mm outside.
- **"Lowest-variance subset"**, the re-referencing of Ojeda Valencia et al.
  (2023), was called a lowest-covariance subset in the menu and the help. It
  ranks the contacts by their variance in the response window, as the authors'
  code; only the name changed.
- **"Lowest-variance subset" after a baseline now warns.** It ranks contacts by
  their variance over all trials pooled, so each trial's offset counts, and the
  authors rank them before the baseline. Re-referencing baseline-corrected
  epochs (the re-referencing step after Preprocess) can choose other contacts:
  on ds004696 sub-02, 26 of the paper's 484 decisions changed. The warning
  gives the order that reproduces the paper (preprocess without the baseline,
  re-reference, then the baseline). CARLA and the common average are unaffected.
- **ICA re-referencing: the broadness test has one degree of freedom fewer than
  contacts**, as the authors' code (the expected weight is the column's own
  mean). With few contacts slightly fewer components count as broad.
  `'weights', 'fieldtrip'` scales the mixing matrix as the authors' code does
  through FieldTrip (runica's sphering matrix divided by its norm), which makes
  their statistic independent of the data's units. `info.unmixing` and
  `info.sphere_norm` are now returned.

- **ICA re-referencing leaves the stimulated contacts out on CCEP epochs**, as
  the other methods do. The projection used every contact, so their artifact
  reached the others: about 3.5 mV in the trial average 10 to 50 ms after the
  pulse on the tutorial sEEG, for responses of about 65 uV. In the epochs of
  each site the mixing matrix now predicts them from the other contacts for the
  projection. Blanking by NaN no longer stops ICA. ICA results on CCEP data from
  earlier versions should not be used; no result of the tutorials relied on them.
- **Pairs that cannot reach significance count as not tested.** A sign-flip test
  has a smallest possible p: 2/2^K with K trials when all sign patterns are used
  (0.0625 with 5 trials; N1, one-sided, 1/2^K), 1/(n_perm + 1) when they are
  sampled, which Bonferroni cannot use beyond 50 tests at the default 1000. When
  that p stays above what the correction accepts, the pair is marked
  `testable = false` (new columns `p_min`, `testable` in the CRP and N1 tables,
  `ieeglab_testable`), with a warning, and is left out of the matrix, degrees
  and density (`n_untestable`) instead of showing as "no response".
- **The menus and the tutorial need no MATLAB toolbox.** The t-test of `run_CRP`
  failed without the Statistics Toolbox, and with it all of CRP, whatever the
  test chosen, with a message about trial counts. It now uses base MATLAB, as do
  CARLA and the lowest-variance subset (`ieeglab_quantile`). The MEF3 reader
  stopped without the Parallel Computing Toolbox. *Check installation* lists
  Biosig for EDF/BDF and no longer lists `corr`.
- EEGLAB prints the version at start-up again (`1.3.0`; it printed `v?` for
  `1.3.0-dev`).
- The re-referencing window shows the ICA options of the previous run on the
  dataset (number of components, p threshold, scaling of the weights) when
  that run used ICA. Help menu entries no longer build their callbacks
  from file names, so a page name with a quote or a space cannot break them.
- A montage multiplies only the contacts it uses, so a NaN in another contact
  stays out of the new channels, and it removes N1 results as well. The heatmap
  averages in the data's class (it copied a whole recording to double, twice).
- Tests: CARLA equals the published code exactly under one seed, multi-trial and
  both optima, and the false-positive rates on noise are checked on over 900
  pairs.
- **CARLA, CRP and the CRP permutation test are much faster, with the same
  results.** CARLA's sweep over reference sizes takes its correlations from the
  trial-by-trial covariances of the response segment, computed once per site,
  with the same bootstrap draws in the same order as the published code: a site
  of 198 contacts and 11 trials went from 734 s to 27 s, the tutorial's sites
  54 to 99 times faster, with the same reference chosen (the tests against the
  published CARLA pass). CRP's projection profiles come from running sums of
  the trial products instead of being recomputed from the first sample for
  each duration (70 times faster, same values to 5e-15), and the permutation
  test evaluates every duration and sign pattern in one matrix product, each
  distinct pattern once so that ties with the observed data stay exact (same
  p-values). On the full ds004696 sub-02 recording (57 sites), on a laptop
  with nothing else running, CARLA went from 6737 s to 6 to 7 minutes; CCEP
  statistics on 1568 of its pairs went from 190-768 s to 15-17 s with
  identical results.
- **Faster import and line-noise removal, same data.** BrainVision recordings
  are read all channels at once and the iEEG channels kept afterwards:
  `pop_loadbv` reads a channel subset one strided pass per channel (full
  ds004080 run: 165 s to 16 s, identical data). The line-noise fit solves its
  least squares by the normal equations (Cholesky; QR when ill-conditioned),
  without copying each window, and the mains-frequency search demodulates all
  harmonics in one product per 30 s (full ds004080 run: 2.2 times faster,
  largest difference 2e-7 uV).
- Stimulation sites resolve through the contacts of each channel
  (`ieeglab_label_contacts`): after a bipolar montage, every channel that uses
  a stimulated contact is treated as stimulated (left out of the reference,
  not tested for its own site), and the dataset is still recognized as CCEP.
  Referential data behave as before. A contact listed under two channels
  now marks both. An event that names contacts all removed as bad (on a lead
  of the dataset) still counts as a stimulation, so the dataset stays CCEP.
- The contacts left out of the common average next to a stimulated pair
  (`'neighbors'`) are on the same lead with the prime kept: LA'3 is not a
  neighbour of LA2.
- *iEEG re-referencing* offers what the data allow: on continuous data the
  common average, ICA re-referencing, bipolar and custom montages; after
  segmentation also CARLA and the lowest-variance subset (CCEP). On continuous
  stimulation data only the montages are offered: the common average and ICA
  wait for epochs, where each pulse's stimulated pair is known and left out.
  On continuous data the common average (ignoring NaN samples, as on epochs)
  and ICA work block by block in the data's own precision (no double copy of
  the recording), and ICA fits its
  unmixing on evenly spaced samples (`max_fit_samples`). Once a montage is
  applied, no further re-referencing is offered.
- **Menu**: the items that need epochs (average heatmap, CCEP analysis, CRP and
  matrix plots, electrode values on the brain, export) are greyed out until the
  data are segmented, and grouped after re-referencing and frequency analysis.
  The heatmap is now *Plot average of epochs, every channel (heatmap)*.
- **Brain surfaces are chosen once** (*iEEGLAB > Choose brain surfaces*, now
  before *Visualize electrodes*; `pop_ieeglab_surfaces`, with `'surf_files'`,
  `'brain', 'template'` or `'brain', 'auto'`). *Visualize electrodes*, *Plot
  electrode values on brain* and the band-power brain map never ask: they use
  the brain chosen, else the one that matches the space of the coordinates.
  A template brain chosen for a dataset is now also used by *Plot electrode
  values on brain* when surfaces were remembered for the participant.
- **Baseline after a montage**: a bipolar or custom montage applied to
  baseline-corrected epochs now applies the baseline correction again, as the
  other re-referencing methods do. The default baseline is a median, and the
  median of a difference is not the difference of the medians: bipolar
  channels of the tutorial kept baselines up to 51 uV away from 0. Montage
  then preprocessing now equals preprocessing then montage for the linear steps.
- **Line noise**: the preprocessing window proposes the power-line frequency and
  its first two harmonics (60, 120, 180 Hz; below Nyquist), still removed by
  fitted sines. The fundamental alone left a 180 Hz peak in the tutorial sEEG.
  The sines of the stimulated contacts are now fitted without the 2 s after
  each of their pulses (`stim_mask_ms`, -10 to 2000 ms): their artifact
  recovery carries tens of uV at the line harmonics for 1 to 2 s, and the fit
  put that back into the rest of the recording (tutorial sEEG, RA4 at 180 Hz:
  75 times the neighbouring frequencies before removal, 338 after; 15 now).
- **Line noise, compared** (help of `ieeglab_line_noise`, with references): on
  the epochs that analyses use (each contact's own stimulation epochs left
  out), a notch changes the tutorial trial average 10-50 ms after the pulse by
  0.76 uV (sEEG) and 0.94 uV (ECoG), the sine fit by 0.32 and 0.44 uV. The
  32 uV given for 1.2.0 included the stimulated contacts' own epochs, where
  the artifact remains. ZapLine and ZapLine-plus, whose spatial components
  include the pulses, changed it by 9 to 400 uV and left most of the 60 Hz on
  the sEEG.

### Fixed

- **Importing a MEF3 recording by a relative path crashed MATLAB on macOS and
  Linux.** The MEF3 reader (meflib) makes a relative path absolute with the PWD
  environment variable, which MATLAB leaves at its start-up folder after a `cd`,
  so it looked in the wrong folder and crashed instead of returning an error.
  `ieeglab_load_mefd` now hands it the absolute path (`ieeglab_abspath`).
  Windows was not affected.
- **Preprocessing left EEGLAB's baseline reminder in `lastwarn`.** `pop_epoch`
  ends with a warning to remove the baseline in the EEGLAB menu; iEEGLAB already
  hid it from the output, and now also restores the previous last warning, so
  scripts that check for warnings no longer see it.
- **Epochs could start one sample early.** An event's latency was its onset
  times the sampling rate, plus 1; for onsets written in decimal seconds this
  often lands just below the sample it names, and EEGLAB's epoching rounds
  down. Latencies within 1% of a sample of a sample time are now put on it.
  Affected: about a third of ds004977 sub-1 run-02's events (4800 Hz) and 43 to
  48% of the stimulation events of ds004696 sub-01, sub-06 and sub-08; not
  ds004696 sub-02, ds004080 or the tutorial data. Re-run analyses of affected
  recordings from loading the events onward: on ds004977
  the shift changed the trial-mean common average by up to 170 uV near the
  pulse (31 uV elsewhere).
- **Lowest-variance subset (`'varsubset'`): blocks of 64 channels as the
  recording's.** The blocks were formed on the channels left after bad and
  non-iEEG channels were removed; the authors' code (Ojeda Valencia et al.,
  2023) keeps every recorded channel, bad ones only flagged, so its blocks are
  channels 1-64, 65-128, ... of the recording. `ieeglab_import` now records the
  recording's channels (`EEG.etc.ieeglab_import.recording_channels`, in
  channels.tsv order) and the blocks follow them (else `chanlocs.urchan`, else
  the dataset's order, as before). On ds004696 sub-02 (256 channels, 198 kept)
  the last block had held 6 contacts, so its reference was a single contact,
  which became zero. Re-run varsubset analyses of datasets with removed
  channels; datasets imported before this version keep the old blocks unless
  re-imported.
- **Re-referencing figure on MATLAB before R2023a** (issue #9): the
  before-and-after figure of preprocessing computed its error band with
  `std(..., 'omitmissing')`, an option added in R2023a; older releases stopped
  with "Invalid option. Option must be 'omitnan' or 'includenan'". It now uses
  `'omitnan'`.

## 1.2.0 (2026-10-25)

### 2026-10-21 to 23

- **Line noise is removed without a filter by default** (`ieeglab_line_noise`,
  `line_method` 'fit'). In windows of 4 s, a sine at the line frequency is fitted
  to the samples away from the pulses (-10 to 300 ms left out) and subtracted; the
  exact mains frequency (within 0.1 Hz of 60 or 50) is found once from each
  continuous stretch of the recording. A notch removes each response's
  own line-frequency content and spreads it up to 1.6 s around the pulse (a 2 Hz
  notch is a 3.3 s filter at 2048 Hz): on the tutorial sEEG it took 32 uV RMS out
  of the trial average around the pulse, the fit 3.6 uV, the same as 600 ms
  before it (line noise 1.7 uV per contact). A wider, shorter notch took twice as
  much. The notch stays available (*Method* in the preprocessing window,
  `line_method` 'notch'). The tutorial results are unchanged.
- *Plot average of all channels (heatmap)* now comes before *iEEG re-referencing*
  in the iEEGLAB menu, in the order of the walkthrough.
- **The brain drawn follows the space of the coordinates**
  (`ieeglab_brain_surfaces`). From `coordsystem.json`: participant coordinates
  (ACPC, ScanRAS, ...) are drawn on the participant's pial surfaces (next to the
  data or in `derivatives/freesurfer/sub-<label>`, GIfTI or FreeSurfer);
  fsaverage coordinates on fsaverage's own pial surfaces, MNI coordinates on them
  as an approximation (fsaverage from FreeSurfer or MNE: `$SUBJECTS_DIR`,
  `$FREESURFER_HOME/subjects`, `~/mne_data`). Without a matching brain the
  window says why and what to do: a template is no longer offered as if it fit
  participant coordinates. The contacts are checked against the surfaces chosen.
  ds004696 sub-02: own pial, 0 of 211 contacts outside; ds004080 (no MRI shared):
  fsaverage, 0 of 88, 0.0 mm. *Plot electrode values on brain* uses the same
  choice when no surfaces were chosen. FreeSurfer surface files (`lh.pial`,
  `rh.pial`) can now be read, besides GIfTI.
- **Brain figures open from a view that suits the electrodes:** sEEG from the
  front, slightly above, showing both hemispheres (a lead running from lateral
  to medial, as in the tutorial, was seen end-on from the side and looked like a
  single contact); ECoG face-on, from outside the brain, along the normal of the
  plane that best fits the contacts (they always opened on the right side, so
  left-hemisphere grids were seen through the brain). Drag to rotate. The figure
  title names the surface files in full.
- The iEEGLAB menu sits right of *Help* on the EEGLAB menu bar (it was before it).
- The average heatmap uses the parula colour map (was blue-white-red), with
  limits symmetric around 0 uV.
- **Import progress.** *Import raw recording* shows a progress window, and the
  command window reports the time elapsed and an estimate of the time left:
  every 16 channels of a MEF3 recording, every 2 minutes of recording (at most 10
  steps) for BrainVision, EDF and BDF files, which are now read in blocks of time
  (the same data as one read).
- The import window says that ECG, EMG, EOG and other channel types can be read
  too (for example for heart-brain analyses with BrainBeats): they stay in the
  dataset, marked non-iEEG, and are left out of the CCEP analysis.
- **Results repeat exactly.** The permutation tests (CRP and N1) and CARLA's
  bootstrap draw from their own random stream with a fixed seed (options `seed`
  and `car_seed`, default 0), so the same data give the same results every run;
  MATLAB's global random state is not touched.
- The preprocessing window proposes the power-line frequency alone (60 or 50 Hz,
  from the recording's `ieeg.json`); harmonics can be typed in.
- The CRP explained-variance histogram outlines the non-significant pairs, so they
  stay visible behind the significant ones.
- **CRP window 15-1000 ms by default** (was 15-500 ms), as in the published CRP
  analyses: with 500 ms, about a quarter of the tutorial's pairs ended exactly at the
  window end. A window longer than the epoch is cut at the epoch end with a
  warning, and the analysis says how many significant pairs last until the end
  of the window.
- **Plot CRP of one site and contact** (`ieeglab_plot_crp`): a new menu item
  that shows one pair as in Miller et al. (2023): the trials and their average
  with the response window and its duration tau_R, the similarity of the trials
  for each candidate duration, the response shape, and its weight and explained
  variance in every trial. The dialog lists each site's contacts, responding
  ones first.
- **CARLA as its authors run it on real CCEP data** (applyCARLARealCCEPs.m):
  sensitive cutoff on, and the 2 contacts on each side of the stimulated pair
  (same lead) left out of the reference. Both were off by default. The
  lowest-variance subset ('varsubset') now defaults to the HAPwave settings:
  20% of the channels, ranked on 15-500 ms.
- **CRP statistics closer to the published analyses.** The correction now runs
  across all tested pairs of the dataset (it ran within each site), as in the
  HAPwave figures. New options: Benjamini-Yekutieli FDR ('by', the published
  correction) and `crp_test` 't-test at tau_R' (the published test, for
  replication). The default test stays the permutation test, which accounts for
  tau_R being chosen from the same data. The results table adds the median
  coefficient of determination (`cod`) and the mean alpha prime
  (`alpha_prime`), the values the HAPwave figures report.
- **CRP on ECoG is off by default** in the CCEP analysis window (N1 is the ECoG
  measure); it can still be ticked. The connectivity matrix passes the new CRP
  options on, and its caption says when the t-test was used.
- **Earlier CCEP history lines now correct across all pairs.** A replayed
  `ieeglab_stats_subject` line from before this version uses the new default
  `correct_scope` 'subject'; add `'correct_scope', 'site'` for the earlier result.
- **N1 amplitude warning at 3000 uV**, where the lab's N1 code takes a peak for a
  saturated recording (it was 1000 uV, reached by real responses next to the
  stimulated pair). 'by' (Benjamini-Yekutieli) is also offered for N1.
- **No more "remove the single-trial ERP baseline" warning** after epoching:
  EEGLAB prints it after every epoching, and iEEGLAB removes the baseline itself.
  Other messages of the epoching step are still shown.
- **Re-referencing defaults belong to each method.** Settings remembered from an
  earlier run apply only when it used the same method, so varsubset after CARLA
  gets 15-500 ms and no neighbours; the history line always names the neighbours.
- **CRP pair figure refuses stale results:** if trials or contacts changed after
  the CCEP analysis, it asks to run the analysis again instead of mixing the two.
  Contact names are matched in any case.
- **Brain surfaces:** FreeSurfer surfaces are moved to scanner coordinates with
  the cras of their volume information (as `mris_convert --to-scanner`), to match
  BIDS electrode coordinates; the coordinate system is read from the
  coordsystem.json paired with the electrodes file that was loaded; other BIDS
  template spaces (Talairach, NIHPD, OASIS30, UNCInfant) get the template brain as
  an approximation; a *Template brain* choice is remembered for both brain
  figures; surfaces remembered for a participant label are offered again only
  within the same dataset.
- The notch frequency of the preprocessing window is taken from the recording's
  own `ieeg.json` when the folder holds several runs (it fell back to 60 Hz).
- **N1 polarity is negative by default** also when `ieeglab_detect_n1` is called
  directly (it was 'abs' there and 'negative' from the CCEP analysis).
- **Epochs -1000 to 1000 ms by default** in the preprocessing dialog (was -500 to
  900 ms), so that the CRP window fits.
- **Contacts whose average is not flat before the pulse are reported.** After
  preprocessing, a contact whose average over epochs deflects before the
  stimulation (3 times the median contact and 3 times what its noise predicts;
  its own stimulation epochs left out) and that the clinicians did not mark bad
  is listed in the command window and in `EEG.ieeglab.baseline_not_flat`. It is
  kept: the channels.tsv labels stay the reference. CRP easily takes such a
  slow, repeated signal for a long response. On the tutorial sEEG this is RA14
  (51 uV against a median of 8 uV); on the full ds004696 sub-02 recording, none.
- **Tutorial sEEG without RB13.** It was the only contact of its lead on the
  brain and looked like an error; the extract now has 17 contacts.

### 2026-10-09

- **Import raw recording** (`pop_ieeglab_import`, `ieeglab_import`): a new menu
  item that reads a recording of a BIDS dataset (MEF3, BrainVision, EDF, BDF,
  .set) with little memory: single precision, a few channels at a time, the
  brain channels only by default (channels.tsv type SEEG, ECOG or DBS), and
  optionally only the stretch around chosen stimulation sites. EEGLAB's BIDS
  import reads every channel as double and saves a copy: 16 minutes and 21 GB
  for OpenNeuro ds004696 sub-02, after which preprocessing ran out of memory on
  a 61 GB machine. `ieeglab_load` shifts the event times when only a stretch
  was read.
- **Fix: MEF3 reader wrongly reported missing.** The check used `exist`, which
  can answer "not a MEX file" for the first function asked about after the
  plugin folder is added to the path. It now looks at the file MATLAB resolves
  (`ieeglab_is_mex`).

### 2026-10-08

- **No high-pass filter by default.** The preprocessing dialog now proposes a
  power-line notch and baseline subtraction only: a zero-phase high-pass can ring
  around the stimulation artifact. The notch defaults to the recording's
  `PowerLineFrequency` (BIDS `ieeg.json`), else 60 Hz.
- **Brain surfaces are asked for once.** *Visualize electrodes* explains in the
  command window and in its dialog what to select (the participant's pial
  surfaces), offers the ones found in `derivatives/freesurfer/sub-<label>` or
  next to the dataset, and remembers the choice for the dataset and the
  participant. Every brain figure then uses them; *Choose brain surfaces*
  changes them. *Plot electrode values on brain* falls back to a template glass
  brain instead of drawing the contacts in empty space.
- **Scalp EEG channels** recorded with the iEEG (channels.tsv type `EEG` next to
  SEEG/ECOG channels) are detected at load and removed unless kept
  (`scalp_eeg`, `'remove'` by default; the dialog asks).
- **Plot average of all channels (heatmap)**: a new menu item
  (`ieeglab_plot_heatmap`), channels by time, usable at any step once the data
  are epoched; each contact's own stimulation epochs are left out.
- **Connectivity matrix.** *Plot connectivity matrix* asks what to show
  (responses, N1 amplitude or latency, CRP duration or explained variance). The
  response view has a key (significant, tested without a response, not tested),
  amplitude keeps its sign on a diverging scale, explained variance is on a
  fixed 0 to 1 scale, and the title names the detection method. The CRP summary
  figure gains an explained-variance panel.
- **Fixes.** The before/after re-referencing figure showed a stimulated contact:
  it now shows the contact with the largest response, own stimulation epochs
  excluded, as mean and SEM. The matrix rebuilt by `ieeglab_ccep_matrix` used
  another N1 polarity (`'abs'`) than *CCEP analysis* (`'negative'`). Figures
  open in their own window without menu bar or toolbar (`ieeglab_figure`).
- **Tutorial folders are flat.** `tutorial/seeg` and `tutorial/ecog` hold the
  `.set` file, its sidecar files and (sEEG) the pial surfaces, with no
  subfolders: open with *File > Load existing dataset*. The T1 MRI is no longer
  shipped. `iEEGLAB_GUI_walkthrough.html` now starts from the recordings as
  downloaded from OpenNeuro.

### 2026-09-30

- **Menu follows the dataset state.** Check installation is the first iEEGLAB
  item and is always available; the other items are greyed out until a dataset
  is loaded (re-referencing until it is epoched). Called without a dataset, the
  functions stop with "no dataset is loaded" instead of a MATLAB indexing error.
- **Clearer dialogs.** Options are greyed out unless the step they belong to
  runs, and each step carries a short description. The event selector lists only
  the columns that can filter, with readable names and the number of events per
  value. Re-referencing has one section per method and a description of the
  selected one. CCEP analysis is grouped into measures, connectivity matrix,
  statistics and output; the matrix's measure (CRP or N1) is now a choice and is
  always run. The seizure-onset-zone option shows how many contacts
  electrodes.tsv labels, and is greyed out when none. Channels bad in
  channels.tsv without a reason read "status bad in channels.tsv, no reason
  given".
- **Seizure-onset zone from a `soz` column.** electrodes.tsv files that mark the
  zone with a yes/no `soz` column (ds004080) are read like the `seizure_zone`
  column (ds004696). On ds004696 sub-02 (native rate), `exclude_soz` removes the 6
  SOZ contacts and `exclude_irritative` the irritative-zone contacts and their
  stimulation trials.
- **Downsampling off by default** in the preprocessing dialog (CCEP measures
  need the native rate).
- **Brain figures.** Sulci are drawn darker than gyri
  (`ieeglab_surface_sulc`, from the mesh alone), so the folding stays visible on
  a transparent surface with MATLAB's current graphics. The figures rotate with
  the mouse and have no toolbars.
- **Tests use the native-rate tutorial datasets** (`tutorial/seeg`,
  `tutorial/ecog`); the 128 Hz `tutorial/dataset_seeg` and `tutorial/dataset_ecog`
  are removed. The sub-02 T1 MRI moved to `tutorial/seeg/sub-02/ses-mri01/anat`.

- **MEF3 check on Apple Silicon.** `ieeglab_check_install` reported the MEF3
  plugin as installed when only its help (.m) files resolved, as on Apple Silicon
  Macs, for which the plugin ships no MEX files. It now requires the compiled
  reader and prints how to build it; `ieeglab_load_mefd` stops with the same hint.
- **Contacts next to the stimulated pair can be left out of the reference.**
  `pop_ieeglab_reref(..., 'neighbors', n)` (a row of the iEEG re-referencing
  dialog; `car_neighbors` in `ieeglab_car`) keeps the contacts of the same lead
  within n of either stimulated contact out of every site's reference, as the
  CARLA publication scripts do with n = 2. With it, CARLA on ds004977 sub-1, site
  RMO8-RMO9, selects the 154 of 206 channels of Huang et al. (2024, Figure 5).
  `EEG.ieeglab.car.groups` records, per site, the reference and excluded channels
  and the CARLA statistics.
- **Tutorial folders renamed** `tutorial/seeg` and `tutorial/ecog`.

- **Electrodes and surfaces checked for a shared space.** `ieeglab_check_coords`,
  called by the electrode plots, warns when more than 10% of contacts lie outside
  the surfaces drawn (`ieeglab_check_coords:spaceMismatch`), which usually means
  the coordinates and surfaces are in different spaces. On ds004696 sub-02 all
  211 contacts are inside the published pial surfaces (median 3.4 mm away).

- **ICA re-referencing** (`ieeglab_icaref`; method `'ica'` in iEEG
  re-referencing), after Michelmann et al. (2018): runica on the good contacts
  with as many components as the data's effective rank (estimated, or given),
  a chi-square test of how uniformly each component's mixing weights spread
  over the contacts, removal of the broad components (p > 0.2), back-projection
  of the local ones. Weights are normalized per component before the test, so
  it does not depend on the data's units (on raw microvolt weights no component
  ever tests as broad); `weights = 'raw'` keeps the literal form. For CCEP data
  the unmixing is estimated on the pre-stimulus samples. runica runs on one
  thread (about 100 times faster at these matrix sizes on a loaded machine) and
  with a fixed seed, so results are reproducible.

- **N1 follows the ECoG convention.** `ieeglab_stats_subject` runs N1 by default
  on ECoG CCEP data only (channel types), counting negative peaks with a 50 uV
  floor on the baseline SD, as erdetect does (`n1_polarity`,
  `n1_min_baseline_sd`). On sEEG the connectivity matrix is built from CRP by
  default, and requesting N1 warns (`ieeglab_stats_subject:n1NotECoG`).

- **iEEG re-referencing is its own step (issue #11).** New menu item iEEGLAB >
  iEEG re-referencing (`pop_ieeglab_reref`): method (CARLA per stimulation site
  for CCEP data; common average; the lowest-covariance subset of Ojeda Valencia
  et al., 2023) and its options in one dialog, where bipolar, Laplacian and
  ICA-based referencing will be added. It runs on preprocessed epochs; when a
  baseline was removed it is removed again afterwards, which gives
  exactly the result of re-referencing inside preprocessing (checked in
  `tests/test_ieeglab_reref.m`, CARLA and CAR). The Preprocess dialog no longer
  re-references; `ieeglab_preprocess` keeps `apply_car` for scripts.

- **Works after EEGLAB's BIDS import (File > Import data > BIDS).** Sidecars are
  found next to the raw BIDS file (from `EEG.BIDS.sourcefile` when EEG-BIDS
  records it, else by mapping its default `derivatives/<pipeline>/sub-...`
  output folder back to the raw dataset). The event column EEG-BIDS moved into
  `EEG.event.type` is followed through `EEG.BIDS.eInfo`, so the stimulation site
  is used instead of `trial_type` (which labelled every pulse the same).
- **Channel labels restored after EEGLAB's BIDS import.** EEG-BIDS assigns
  electrodes.tsv rows to channels by position; on ds004696 sub-02 this gives most
  contacts the wrong label. While every channel is present, labels are restored
  from channels.tsv (data order) with warning `ieeglab_load:bidsImportLabels`,
  and coordinates are matched by name. The fix itself is on branch
  `fix-chanlocs-by-name` of EEG-BIDS (2c03423), to be proposed upstream.
- **No vistasoft needed (issue #8).** `ieeglab_read_gifti` reads .surf.gii files
  (ASCII, base64, gzip; either array order), identical to the @gifti class on all
  tutorial surfaces. `ieeglab_check_install` now lists the MEF3, bva-io and
  EEG-BIDS plugins instead of vistasoft and matmef.
- **Issue #9:** the variance in the legacy fixed-fraction CAR no longer uses
  `var(..., 'omitnan')`, which failed on some MATLAB installations.
- **Native-rate tutorial datasets** `tutorial/seeg` (ds004696
  sub-02, 18 contacts, 3 sites, 2048 Hz) and `tutorial/ecog`
  (ds004080 sub-ccepAgeUMCU02, 20 contacts, 3 sites, 2048 Hz), each a small BIDS
  dataset, built and checked against the source by `tutorial/make_tutorial_datasets.m`.
- **Test: `tests/test_ieeglab_bids_import.m`** (GIfTI reader, sidecar lookup,
  loading after `pop_importbids`).
- **Divisive baseline correction removed.** It is not meaningful for
  time-domain iEEG (the baseline mean is near zero after high-pass filtering);
  only subtraction is offered.
- **Tutorial rewritten** for the native-rate datasets (`ieeglab_tutorial.m` and
  the README), sEEG with CRP and ECoG with N1.
- Events whose type is empty or `n/a` are dropped whichever event field is used.

### 2026-09-21

- **N1 detection gains erdetect's rule as options.** `ieeglab_detect_n1` now
  takes `polarity` ('abs' default, 'negative' as erdetect, 'positive') and
  `min_baseline_sd` (default 50 uV), a floor on the baseline SD, so threshold
  3.4 gives erdetect's effective 170 uV criterion. erdetect-equivalent settings
  are documented in the header. Not yet covered by tests.
- **A baseline that does not fit the epoch is clamped, not fatal.** It is
  reduced to the available pre-stimulus period with warning
  `ieeglab_detect_n1:baselineClamped`. erdetect with its default -1000 to
  -100 ms baseline returns zero detections silently on shorter epochs.
- **Tutorial: real `channels.tsv` added** for sub-02 (from ds004696), so the
  clinician bad-channel path is exercised; ROP3, ROP5, ROP6 are marked bad.
- **Test: `tests/test_crp_vs_python.m`** checks `run_CRP.m` against an
  independent implementation on fixed synthetic data
  (`tests/reference/crp_test_*.csv`, `crp_python_reference.json`).
- **Tests follow the tutorial's clinician labels.** Four tests assumed the tutorial had
  no `channels.tsv`; they now expect ROP3, ROP5 and ROP6 to be bad from load, and
  the matrix in-degree to be NaN for contacts never tested. Suite: 80 tests.

## 1.1.0 (2026-09)

### Scientific fixes: re-run any CCEP analysis made with 1.0

- **Re-referencing was not CARLA and leaked the stimulation artifact.** The step
  labelled "aCAR" and cited as Huang et al. (2024) implemented the older fixed-
  fraction variance CAR (Valencia et al. 2023), and its stimulated-contact
  exclusion silently never ran: on the tutorial dataset 22 of 30 checked trials
  had a stimulated contact inside the common average. CARLA is now implemented
  from the published code and **validated against it** (identical to 1e-9 on
  the deterministic path), and 0 of 14 stimulation sites leak.
- **CARLA is CCEP-only.** On non-CCEP data it falls back to a plain CAR with an
  explanation.
- **The "1/f" baseline was removed.** It performed spectral whitening, not
  baseline correction, and broke Hermitian symmetry so part of the signal was
  discarded.
- **Baseline correction is guarded** against windows outside the epoch, windows
  crossing t = 0, too few samples, and overlap with the blanked stimulation
  window. Only subtractive baselines are offered.
- **Removing a contact no longer drops unrelated trials.** Several steps matched
  stimulation sites with a substring test, so removing `RA1` also removed every
  `RA10-RA9` trial.
- **Electrode coordinates are never assigned by row order silently.** When no
  label matched, the loader relabelled every channel by TSV row and reported a
  100% match.

### Other fixes

- **N1 significance ignored that the peak was searched for.** The z-score of
  the largest deflection in the window was tested as if the latency were fixed.
  p-values now come from a sign-flip permutation test whose statistic is the
  same maximum over the window (exact for few trials), FDR across contacts.
  The z >= 3.4 rule is still available as `method = 'sd'`.
- **CRP significance was biased by the choice of response duration.** tau_R
  is the argmax of the projection profile; a t-test at that duration rejected
  far above its nominal rate on noise. Replaced by a permutation null that
  repeats the selection.
- **Bad channels:** indices refer to the dataset passed in (they were applied
  after other channels had been removed, hitting the wrong contact); trials
  that stimulate a marked-bad contact are always dropped, not only when an
  unrelated option is on; `exclude_soz` removes the contacts as its label says.
- **Event selection:** `boundary` markers are never deleted (epochs spanning
  removed data were being kept); a filter given as text no longer matches
  single characters and silently empties the dataset; rare conditions are
  counted per site, so `ROP2-ROP4` and `ROP4-ROP2` are one site.
- **Re-running preprocessing** no longer re-applies steps stored by an earlier
  run (a second high-pass, a second CARLA), and pre-1.0 option names stored on
  a dataset no longer override explicit options.
- **History lines replay.** Preprocessing, CCEP analysis, the matrix, export and
  the electrode plot now return commands that reproduce the run without a
  dialog (preprocessing previously returned a constant string).
- **Blanking** works on every epoch of epoched data (it blanked only the first)
  and `blank_method = 'nan'` survives filtering (the whole recording became NaN).
- **Re-referencing:** the legacy variance-subset CAR reproduces the HAPwave code
  exactly (block-wise means); non-CCEP data form one reference group instead of
  one per condition; `EEG.ref` is set only when a reference was applied; CARLA
  ranks on finite samples instead of collapsing to two channels.
- **Connectivity matrix:** contacts never tested have NaN degree, not 0; a
  matrix that no longer matches recomputed N1/CRP results is detected, and
  export and plots refuse it.
- **Export** works on datasets without clinician annotations, checks every
  target before writing when `overwrite = false`, rejects unknown formats, and
  writes amplitude/latency matrices for significant responses only.
- **Electrode maps** show only significant responses for per-site metrics, and
  latency maps leave out each contact's own stimulation trials (its artifact
  dominated the map) and honour `'site'`.
- **Loader:** BIDS sidecars are matched by entities, not by the first file in
  the folder; events with `n/a`, negative or out-of-range onsets are dropped
  explicitly; `boundary` events are kept; coordinates with comma decimals or
  duplicate rows are handled.

### New

- CCEP connectivity matrix (stimulation sites × contacts) with in/out degree,
  and a matrix plot.
- N1 detection (amplitude, latency, FDR-corrected significance).
- Stimulation-artifact blanking before filtering (issue #10).
- Bad channels from clinician labels: BIDS `channels.tsv` status, `seizure_zone`
  in `electrodes.tsv`, an explicit list, or optional automatic detection. Marked
  at load, removable at preprocessing; marked channels stay out of the reference.
- Events marked `status = bad` in `events.tsv` are dropped at load.
- Results export: TSV (BIDS derivatives style, `n/a` for missing), JSON
  provenance, and a MAT bundle.
- Electrode values on the brain (`ieeglab_topoplot`), also offered in EEGLAB's
  Plot menu, as the intracranial counterpart to scalp topographies.
- `ieeglab_stats_subject` runs N1, CRP, the matrix and export as switchable
  stages; CRP was previously unreachable from the plugin.
- Every step can run without dialogs (`opt` argument), including loading, which
  finds BIDS sidecar files automatically.
- `ieeglab_check_install`, and a startup check that every menu item resolves.
- 50+ headless tests, including 7 that validate CARLA against the reference.

### Fixed issues

#1 dependency check · #2 mesh re-selection · #3 multi-mesh rendering ·
#4 EEGLAB window not updated after preprocessing · #10 filter ringing ·
#12 unclear dialog labels

## 1.0.0 (2025-12)

Initial release.
