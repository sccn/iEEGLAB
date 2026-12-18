# Heartbeat-evoked responses with BrainBeats (ds004696)

Data prepared with iEEGLAB can go on to other EEGLAB plugins. Here, [BrainBeats](https://github.com/amisepa/BrainBeats) finds the heartbeats in the ECG recorded with stereo-EEG and computes, at every bipolar pair, the heartbeat-evoked potential (HEP), the power of the activity locked to the heartbeats with the HEP subtracted (HRSP) and the phase consistency across heartbeats (HRPC), each tested against surrogate heartbeats. The data are the resting stretch, before the first stimulation pulse, of one participant of the sEEG dataset of the first tutorial. Install iEEGLAB ([Installation](https://github.com/sccn/iEEGLAB#installation)) and BrainBeats (**File > Manage EEGLAB extensions**, or a clone of its repository in `eeglab/plugins`; intracranial EEG needs its version from 17 Dec 2026 or later).

## Data

sub-07 of [ds004696](https://openneuro.org/datasets/ds004696) (CC0): 1.3 GB with the [AWS command line](https://aws.amazon.com/cli/) (no account needed). Reading MEF3 files needs the **MEF3** plugin (**File > Manage EEGLAB extensions**).

```
aws s3 sync --no-sign-request s3://openneuro.org/ds004696 ds004696 --exclude "*" --include "sub-07/*" --include "dataset_description.json" --include "participants.tsv"
```

sub-07 has 225 contacts on 15 depth leads and an ECG channel. The stimulation starts at 392 s: the 391 s before it are at rest. Its heart rate (69 beats per minute) is the slowest of the dataset's participants with a usable ECG, which matters: BrainBeats leaves out every heartbeat followed by the next one before the end of its epoch, so that no epoch holds the next QRS complex.

## Steps

The import reads the ECG with the contacts and keeps it aside, unfiltered (`EEG.ieeglab.heart`), so that the bad channels, filters and montage never treat it as a contact; BrainBeats puts it back by itself.

### 1. Import, preprocessing, bipolar montage

The resting stretch (the ECG kept aside); a 0.5-Hz high-pass, line noise fitted at 60 Hz and the contacts marked bad in `channels.tsv` removed; a bipolar montage; 512 Hz.

```matlab
d = fullfile('ds004696', 'sub-07', 'ses-ieeg01', 'ieeg');
f = fullfile(d, 'sub-07_ses-ieeg01_task-ccep_run-01_ieeg.mefd');
ev = readtable(strrep(f, '_ieeg.mefd', '_events.tsv'), 'FileType', 'text', 'Delimiter', '\t');
EEG = ieeglab_import(f, 'time_range', [0 min(ev.onset) - 1]);
EEG = ieeglab_load(EEG, struct());
EEG = ieeglab_preprocess(EEG, struct('apply_highpass', true, 'highpass', 0.5, 'apply_notch', true, 'notch', 60, ...
    'line_method', 'fit', 'remove_bad_channels', true, 'apply_epoch', false, 'apply_car', false, ...
    'apply_baseline', false, 'plot', false));
EEG = ieeglab_apply_montage(EEG, ieeglab_montage(EEG, 'bipolar'), false);
EEG = pop_resample(EEG, 512);
```

> **Expect.** 391 s of 225 contacts at 2048 Hz, and its ECG kept aside; 39 contacts marked bad and removed; the line noise found at 60.013 Hz; 168 bipolar pairs (consecutive contacts only: a removed contact leaves a gap, never a pair that skips it), at 512 Hz.

### 2. BrainBeats

```matlab
HEP = brainbeats_process(EEG, 'analysis', 'hep', 'heart_signal', 'ecg', 'heart_channels', EEG.ieeglab.heart.labels(1), ...
    'clean_eeg', false, 'hep_surrogates', 100, 'keep_heart', true);
```

BrainBeats puts the ECG back (resampled to 512 Hz like the contacts), sees that the data are intracranial (they come from iEEGLAB) and analyses each contact: no scalp maps, no EEG cleaning (its cleaning is made for scalp EEG and is refused here). It finds the R-peaks (Pan & Tompkins, 1985), removes implausible and ectopic beats (Lipponen & Tarvainen, 2019) and the heartbeats followed by the next one within 650 ms, and epochs from -300 to 600 ms without baseline correction. Before the measures and their surrogates, each pair is clipped at 10 robust standard deviations (`'hep_winsor'`): interictal discharges give stereo-EEG heavy tails, which would make the surrogate HEPs heavy-tailed and the test blind.

> **Expect.** R-peak quality "ok" (median beat-template correlation 0.98); 430 heartbeats; 0.18% of the samples clipped (6.0% of LZ10-LZ11, the noisiest pair); 135 of 77,280 points (pairs by latencies) different from the 1000 surrogate HEPs, on three pairs, with the maximum statistic over pairs and latencies (threshold |z| = 4.7; without clipping it is 10.2). No pair differs in HRSP; HRPC differs at LK4-LK5 from 4 to 6 Hz.

![Heartbeat-evoked responses of ds004696 sub-07](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/hep_ds004696.png)

*(a) HEP of each bipolar pair against the surrogates (z), pairs grouped by lead; outlined, the family-wise points. (b) The two pairs of lead LK, the 95% range of their surrogates (shaded) and the ECG average (grey, scaled); bars, the family-wise latencies. (c) HRSP and (d) HRPC of LK4-LK5. The figure is drawn by `validation/figures/figures_hep.py` from the output of `validation/hep_brainbeats_ds004696.m`.*

## What the response is

Two pairs of lead LK, outside the seizure-onset zone, respond with opposite polarities: LK6-LK7 from 150 to 410 ms (-2.8 µV at 346 ms) and LK4-LK5 from 260 to 350 ms (+2.9 µV at 336 ms). Before calling it neural, check what else is locked to the heartbeat:

- **The heart's electric field.** It reaches every contact at the QRS complex (here at 25 ms, global field power 3.3 µV, `HEP.brainbeats.cfa`). The LK response is later, reverses polarity between neighbouring contacts, and its size does not follow the ECG's from one heartbeat to the next (Spearman correlation with the R and T wave amplitudes, |r| ≤ 0.05). In sub-01, by contrast, 43 of 45 family-wise points fall on the QRS (-2 to 31 ms) and follow the ECG (correlation up to 0.85): the QRS complex in bipolar pairs.
- **Arterial pulsation.** Local and locked to the heartbeat. The LK response begins before the R-peak with the opposite sign (z = -4.6 at LK4-LK5), as a waveform that repeats with each cardiac cycle would, and contacts LK5 and LK6 lie in white matter next to the insula (LK7, superior circular sulcus). ds004696 has no pulse recording to tell the two apart; record a PPG if you can.
- **Phase reset or added wave.** A phase reset realigns ongoing activity at each heartbeat without adding power; an added evoked wave raises the power by its own (Sauseng et al., 2007; Park et al., 2018). BrainBeats tests it at 4-8 Hz, 100 to 300 ms after the R-peak (`HEP.brainbeats.phase_power`, with a figure and a short report): LK4-LK5, LK6-LK7 and RX4-RX5 are phase-locked to the heartbeat (family-wise), but the locked power is at most 2% of their theta power, less than their power changes by chance, so the power cannot tell the two apart ("unclear"). Subtracting the HEP from each heartbeat cannot either: it removes the phase locking in both cases.
- **False positives.** With the heartbeat train shifted in time 200 times, no shift gave a family-wise point (`hep_brainbeats_ds004696(dataDir, '07', outDir, 200)`).

## References

- Cannard, C., Wahbeh, H., & Delorme, A. (2024). BrainBeats as an open-source EEGLAB plugin to jointly analyze EEG and cardiovascular signals. *Journal of Visualized Experiments*, (206), e65829. https://doi.org/10.3791/65829
- Lipponen, J. A., & Tarvainen, M. P. (2019). A robust algorithm for heart rate variability time series artefact correction using novel beat classification. *Journal of Medical Engineering & Technology, 43*(3), 173-181. https://doi.org/10.1080/03091902.2019.1640306
- Park, H.-D., Bernasconi, F., Salomon, R., Tallon-Baudry, C., Spinelli, L., Seeck, M., Schaller, K., & Blanke, O. (2018). Neural sources and underlying mechanisms of neural responses to heartbeats, and their role in bodily self-consciousness: An intracranial EEG study. *Cerebral Cortex, 28*(7), 2351-2364. https://doi.org/10.1093/cercor/bhx136
- Sauseng, P., Klimesch, W., Gruber, W. R., Hanslmayr, S., Freunberger, R., & Doppelmayr, M. (2007). Are event-related potential components generated by phase resetting of brain oscillations? A critical discussion. *Neuroscience, 146*(4), 1435-1444. https://doi.org/10.1016/j.neuroscience.2007.03.014
- Ojeda Valencia, G., Gregg, N. M., Huang, H., Lundstrom, B. N., Brinkmann, B. H., Pal Attia, T., Van Gompel, J. J., Bernstein, M. A., In, M.-H., Huston, J., III, Worrell, G. A., Miller, K. J., & Hermes, D. (2024). *HAPwave_bids* (Version 1.0.1) [Data set]. OpenNeuro. https://doi.org/10.18112/openneuro.ds004696.v1.0.1
- Pan, J., & Tompkins, W. J. (1985). A real-time QRS detection algorithm. *IEEE Transactions on Biomedical Engineering, BME-32*(3), 230-236. https://doi.org/10.1109/TBME.1985.325532
