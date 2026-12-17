# Entropy and aperiodic activity with ASCENT: NREM and REM sleep (ds003848)

One value per contact: fuzzy or sample entropy, fractal dimension, or the exponent of the aperiodic (1/f-like) part of the power spectrum, computed by the [ASCENT](https://github.com/amisepa/Ascent) plugin (Cannard & Delorme, 2026) on iEEGLAB data. The example compares NREM and REM sleep of the same night at the same ECoG contacts, where both measures have a known answer: the exponent is steeper in NREM sleep (Lendner et al., 2020) and entropy lower. Install iEEGLAB ([Installation](https://github.com/sccn/iEEGLAB#installation)); **iEEGLAB > Entropy and aperiodic activity (ASCENT)** offers to install ASCENT (2.2 or later) when it is missing. ASCENT on iEEG is in the development version (clone the repository) until the next release.

## Data

Two participants of [ds003848](https://openneuro.org/datasets/ds003848) (RESPect long-term recordings, CC0; Demuru et al., 2021), the two whose night holds both stages: overnight ECoG at 2048 Hz, NREM and REM sleep scored by clinicians in `events.tsv` (`trial_type` sleep, `sub_type` NREM or REM, and the 10-min "sws selection" and "rem selection" they picked as representative). About 8 GB with the [AWS command line](https://aws.amazon.com/cli/) (no account needed); the pial surfaces are for the brain maps only. Reading BrainVision files needs the **bva-io** plugin (**File > Manage EEGLAB extensions**).

```
aws s3 sync --no-sign-request s3://openneuro.org/ds003848 ds003848 --exclude "*" --include "sub-RESP0521/ses-1/ieeg/*run-030344*" --include "sub-RESP0699/ses-1/ieeg/*run-030608*" --include "sub-RESP0*/ses-1/ieeg/*_electrodes.tsv" --include "sub-RESP0*/ses-1/ieeg/*_coordsystem.json" --include "derivatives/surfaces/sub-RESP0521/*" --include "derivatives/surfaces/sub-RESP0699/*" --include "dataset_description.json" --include "participants.tsv"
```

## Steps

From the command line. `validation/ascent_ds003848.m` runs all of it (about 20 minutes for both participants):

```matlab
addpath(fullfile(fileparts(which('eegplugin_ieeglab')), 'validation'))
T = ascent_ds003848('ds003848', 'ascent_out');
```

What it does, for each participant and stage:

1. **Epochs.** The clinicians' selection of each stage, else its longest scored interval (RESP0521 has no "sws selection": its NREM epochs come from its longest NREM interval), cut into 30-s epochs that overlap no annotated artefact; the same number in both stages, at most 10.
2. **Import and bad contacts.** `ieeglab_import` reads each interval with 2 s on both sides. Contacts marked bad in `channels.tsv`, flat, or of extreme variance (robust z of the log standard deviation above 5) are removed, and only the contacts good in both stages are kept: one contact far off would otherwise enter every contact through the common average.
3. **Line noise, reference, rate.** Sines at 50, 100 and 150 Hz fitted and subtracted (`ieeglab_line_noise`), common average (`ieeglab_car`), resampled to 256 Hz (ASCENT's reference rate) and the 2 s margins removed.
4. **ASCENT on each epoch**, and each contact's median over its epochs:

```matlab
[~, Rf] = ieeglab_ascent(X, 'measure', 'FuzzEn', 'm', 2, 'r', 0.15, 'n', 2, 'tau', 1);               % fuzzy entropy
[~, Rk] = ieeglab_ascent(X, 'measure', 'Aperiodic', 'aperiodicmode', 'knee', 'freqrange', [1 45]);    % knee fit
[~, Rx] = ieeglab_ascent(X, 'measure', 'Aperiodic', 'aperiodicmode', 'fixed', 'freqrange', [30 45]);  % Lendner et al.'s range
Rk.exponent, Rk.knee_hz, Rk.r_squared                                                                % one value per contact
```

On your own data, `pop_ieeglab_ascent(EEG)` asks for the measure and its options, and `ieeglab_plot_ascent(EEG, 'FuzzEn')` draws the values on the brain (or as bars grouped by lead when the contacts have no coordinates).

> **Expect.** 53 contacts (RESP0521) and 54 (RESP0699), 10 epochs per stage; after the common average, the median correlation between contacts is near 0 (-0.04 to 0.02). Fuzzy entropy, NREM to REM: 0.13 to 0.30 (RESP0521, higher in REM at 52 of 53 contacts) and 0.09 to 0.18 (RESP0699, 51 of 54). Exponent of the knee fit: 2.49 to 2.19 (flatter in REM at 41 of 53) and 2.54 to 2.27 (43 of 54); the knee fit's r² is about 0.97 to 0.98. Exponent from 30 to 45 Hz: 2.57 to 2.10 in RESP0521, no difference in RESP0699 (3.12 and 3.01).

![Entropy and aperiodic activity in NREM and REM sleep](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/ascent_ds003848.png)

*(a, b) Power spectra, median of the contacts of each participant; dotted, 30 and 45 Hz. (c) Fuzzy entropy, REM minus NREM, at each contact of RESP0521, on the participant's cortex. (d-f) Each contact's value in NREM and REM sleep (median of its epochs), with the median of the contacts (black): fuzzy entropy, the exponent of the knee fit from 1 to 45 Hz, and the exponent of the fit from 30 to 45 Hz.*

## Reading the result

- **The unit is the epoch, not the contact.** The contacts share the epochs and the common average, so the per-contact test describes the recording. On the median over contacts of each epoch, every REM epoch is apart from every NREM epoch for fuzzy entropy and the knee-fit exponent in both participants (10 against 10, exact Mann-Whitney p = 1.1 × 10⁻⁵, its minimum), and for the 30 to 45 Hz exponent in RESP0521 only.
- **Entropy and the exponent see one change.** With a tolerance set as a fraction of each epoch's standard deviation, which slow waves dominate in NREM sleep, entropy follows the shape of the spectrum: across contacts, its change follows the change in the share of power from 20 to 45 Hz (Spearman ρ = 0.96 and 0.94), and the epochs' standard deviation is lower in REM sleep at 50 of 53 and 54 of 54 contacts. Both measures see power moving from slow to fast activity.
- **Stage is also time of night.** Each stage is one block of consecutive epochs (6 and 18 min apart in the two participants).
- **Fixed ranges are fragile.** RESP0699's REM spectrum has a narrow peak near 30 Hz, at the edge of the 30 to 45 Hz range, which is the likely reason that fit shows nothing there.
- **Two participants.** Statistics are within participant; there is no test across participants.

## References

- Cannard, C., & Delorme, A. (2026). Introducing the "ASCENT" EEGLAB plugin: Aperiodic signal complexity estimation for neurophysiological time series. *Entropy, 28*(12), 1301. https://doi.org/10.3390/e28121301
- Demuru, M., Zweiphenning, W., Hermes, D., Leijten, F., & Zijlmans, M. (2021). *Dataset clinical epilepsy iEEG to BIDS: RESPect_longterm_iEEG* (Version 1.0.3) [Data set]. OpenNeuro. https://doi.org/10.18112/openneuro.ds003848.v1.0.3
- Gao, R., van den Brink, R. L., Pfeffer, T., & Voytek, B. (2020). Neuronal timescales are functionally dynamic and shaped by cortical microarchitecture. *eLife, 9*, e61277. https://doi.org/10.7554/eLife.61277
- Lendner, J. D., Helfrich, R. F., Mander, B. A., Romundstad, L., Lin, J. J., Walker, M. P., Larsson, P. G., & Knight, R. T. (2020). An electrophysiological marker of arousal level in humans. *eLife, 9*, e55092. https://doi.org/10.7554/eLife.55092
