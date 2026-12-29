# Condition contrasts: faces against buildings (ds004194)

A visual task, analysed as ERPs are on the scalp: at every contact, do the responses to two categories of images differ, when, and at which frequencies? The data are one participant of the Visual ECoG dataset (Groen et al., 2022; Brands et al., 2024): grids and strips over occipital and temporal cortex and four depth leads, who saw images of six categories (bodies, buildings, faces, objects, scenes, scrambled) in random order, 96 of each over four runs. Faces against buildings is a contrast with a known answer in ventral temporal cortex. Install iEEGLAB first ([Installation](https://github.com/sccn/iEEGLAB#installation)). Condition contrasts are in the development version (clone the repository) until the next release.

## Data

sub-p12 of [ds004194](https://openneuro.org/datasets/ds004194) (CC0), session nyuecog01, task sixcatloctemporal, runs 1 to 4: 165 MB with the [AWS command line](https://aws.amazon.com/cli/) (no account needed). Keep the folder structure. Reading BrainVision files needs the **bva-io** plugin (**File > Manage EEGLAB extensions**).

```
aws s3 sync --no-sign-request s3://openneuro.org/ds004194 ds004194 --exclude "*" --include "sub-p12/ses-nyuecog01/ieeg/*sixcatloctemporal*" --include "sub-p12/ses-nyuecog01/ieeg/*_electrodes.tsv" --include "sub-p12/ses-nyuecog01/ieeg/*_coordsystem.json" --include "dataset_description.json" --include "participants.tsv" --include "task-sixcatloctemporal_events.json"
```

Each run holds 144 images, 24 per category. Half are shown once for one of six durations (17 to 533 ms), half twice for 133 ms with one of six gaps (17 to 533 ms): the event names (`trial_name`) say both, for example `FACES-TWOPULSE-4`. Every category has the same twelve timings, so pooling them keeps the categories comparable.

## Steps

### 1. Import, events, preprocessing (each run)

**iEEGLAB > Import raw recording**: the `ds004194` folder, then run 1. Then **Load electrode coordinates and events**: *Column holding the event/condition name* `trial_name`. Then **Preprocess iEEG data**: untick *Drop stimulation sites / conditions with too few trials* (each timing of each category has 2 trials per run; the contrast pools them), line noise 60 120 180 Hz, epochs -500 to 1000 ms, baseline -200 to 0 ms. Do the same for runs 2, 3 and 4.

> **Expect.** 76 of 91 channels (56 ECoG, 20 depth contacts), each with its position; 3 depth contacts marked bad in `channels.tsv` (DAM03, DPM05, DPI04, "spikes") and removed. The recording names the contacts G1, PT1, DAM1, the sidecar files G01, PT01, DAM01: the import uses the sidecar names and says so. 144 epochs per run.

```matlab
d = fullfile('ds004194', 'sub-p12', 'ses-nyuecog01', 'ieeg');
for r = 1:4
    EEG = ieeglab_import(fullfile(d, sprintf('sub-p12_ses-nyuecog01_task-sixcatloctemporal_acq-clinical_run-%02d_ieeg.vhdr', r)));
    EEG = ieeglab_load(EEG, struct('event_field', 'trial_name'));
    EEG = ieeglab_preprocess(EEG, struct('apply_notch', true, 'notch', [60 120 180], 'apply_epoch', true, ...
        'epoch_window', [-500 1000], 'remove_bad_channels', true, 'apply_baseline', true, 'baseline_period', [-200 0]));
    ALLEEG(r) = EEG;
end
```

### 2. Merge the runs, common average

**Edit > Merge datasets**: the four preprocessed runs. Then **iEEGLAB > iEEG re-referencing**: *Common average (all good channels)*.

> **Expect.** 576 epochs, 73 contacts.

```matlab
EEG = pop_mergeset(ALLEEG, 1:4, 0);
EEG = pop_ieeglab_reref(EEG, 'method', 'car');
```

### 3. High-frequency activity

**iEEGLAB > Compare conditions**: type `FACES*, BUILDINGS*` (a `*` takes every timing), *Measure* power of a band, *Band* 70 150, *Window tested* 0 800, *Baseline* -300 0, the rest as it is (clusters over time, false discovery rate over contacts, 5000 permutations).

![Compare conditions](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/K3_contrast_window.png)

> **Expect.** 6 of 73 contacts differ, all with more 70-150 Hz power for faces: G01, G02, G19, PT03, PT04 and DPM04. PT04 differs most (p = 0.0002, 0.007 after the false discovery rate): power rises to about 11.5 dB for faces and 5 dB for buildings, faces 3.9 dB above buildings over 0 to 800 ms, one cluster from 70 to 650 ms. With contact coordinates, a second figure draws each significant contact's difference on the brain.

![High-frequency activity, faces against buildings](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/K4_contrast_band.png)

```matlab
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*'}, 'names', {'faces', 'buildings'}, ...
    'measure', 'band', 'band', [70 150], 'window', [0 800], 'baseline', [-300 0]);
EEG.ieeglab.contrast.contacts(EEG.ieeglab.contrast.contacts.significant, :)
```

### 4. Time-frequency power

The same, *Measure* time-frequency power, *Frequencies* `[8:4:40 50:10:150]`.

> **Expect.** 5 contacts differ: G01, G02, PT03 and PT04 with more power for faces, G10 with less. At PT04 the cluster covers 8 to 150 Hz from about 50 to 800 ms, a broadband increase strongest above 30 Hz; its edges are descriptive.

![Time-frequency power at PT04](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/K5_contrast_timefreq.png)

```matlab
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*'}, 'names', {'faces', 'buildings'}, ...
    'measure', 'timefreq', 'freqs', [8:4:40 50:10:150], 'timestep', 20, 'window', [0 800], 'baseline', [-300 0], 'channel', 'PT04');
```

### 5. Evoked responses

The same, *Measure* evoked response, *Baseline* empty (removed in step 1).

> **Expect.** 5 contacts differ: G01, G09, PT02 and PT04 more positive for faces, G13 more negative. At G01 the response to faces stays positive from about 110 to 670 ms while that to buildings goes negative (p = 0.0002).

![Evoked responses](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/K6_contrast_erp.png)

```matlab
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*'}, 'names', {'faces', 'buildings'}, 'window', [0 800]);
```

### 6. Six categories

Select all six categories, or type `FACES*, BUILDINGS*, BODIES*, OBJECTS*, SCENES*, SCRAMBLED*`, *Measure* power of a band: does any category differ from the others (Welch's F)?

> **Expect.** 12 contacts differ: the six of step 3 and G03, G10, G11, G12, G18 and G26. At PT04, faces stand out; bodies, buildings and objects come next, scenes and scrambled images last. Welch's F says that some category differs, not which: compare two of them (step 3) to find out.

![Six categories](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/K7_contrast_six.png)

```matlab
EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*', 'BODIES*', 'OBJECTS*', 'SCENES*', 'SCRAMBLED*'}, ...
    'names', {'faces', 'buildings', 'bodies', 'objects', 'scenes', 'scrambled'}, ...
    'measure', 'band', 'band', [70 150], 'window', [0 800], 'baseline', [-300 0], 'channel', 'PT04');
```

## How the test works

Trials are the unit, so the answer is about this participant's contacts. At every time (and frequency), Welch's t compares the two conditions (Welch's F compares more), given as the z with the same p on its own degrees of freedom. The condition labels of the trials are shuffled 5000 times, the same way for every contact, and everything is computed again (Maris & Oostenveld, 2007). Within a contact, times (and frequencies) beyond the threshold of p < 0.05 that touch form clusters; a cluster's p is the share of shuffles whose heaviest cluster is at least as heavy. Each contact's p is that of its strongest cluster, and the false discovery rate is controlled over contacts; at the contacts kept, a cluster is significant at the level that matches the contacts kept (Benjamini & Bogomolov, 2014). A cluster says that the conditions differ, not exactly when or at which frequencies (Sassenhagen & Draschkow, 2019): its edges are descriptive. The difference over the whole window (`window_diff`) is the effect size to report; the mean over a cluster is biased upward, since its points were chosen for being large.

Unequal trial counts are fine. On 1/f noise with no difference between the conditions (2000 simulated contacts each, `validation/simulate_contrast_null.m`), 4.1% to 5.8% of contacts pass at 0.05 over seven designs, from 20 against 20 trials to 100 against 400, with equal variances or twice the standard deviation in one condition; 15 against 60 trials with the larger variance in the smaller condition gives 4.8% with clusters and 5.3% with the maximum statistic. With the pooled variance (FieldTrip's `indepsamplesT`), a permutation test goes far off its level when the counts and the variances both differ: 30% and 56% for that design. Welch's t alone is not enough with few trials (5.8% and 9.2%): the observed t and the shuffled ones have different degrees of freedom, which the conversion to z removes.

## Against FieldTrip

`validation/validate_contrast_ds004194.m` runs FieldTrip's `ft_timelockstatistics` and `ft_freqstatistics` (Monte Carlo, clusters, `indepsamplesT`) on the same epochs and the same single-trial power, contact by contact, with iEEGLAB's pooled variance: the t values agree to 3 × 10⁻¹⁴, and all 3,311 clusters of the six comparisons have the same points and the same mass. FieldTrip compares a positive cluster with the heaviest positive cluster of each shuffle (and a negative one with the heaviest negative), then doubles the p; iEEGLAB compares each cluster with the heaviest of either sign. The two-sided p therefore differ by definition (median 0.001 to 0.03), and 71 to 73 of the 73 contacts reach the same decision at 0.05. One-sided, where the two definitions are the same, they differ by a median of 0.002 to 0.006, within 2.8 standard errors of the difference between two sets of 2000 random shuffles. It also runs FieldTrip's whole pipeline from the raw files (band-stop filters, common average, epochs, `mtmconvol` with a Hann taper): the t values correlate at r = 0.999 for evoked responses and 0.98 for 70-150 Hz power, and 73 and 67 of the 73 contacts reach the same decision.

## Against the authors' selective contacts

Brands et al. (2024) list, for the four participants they analysed (sub-p11 to sub-p14), the contacts they call selective for one category; the lists are in the dataset's derivatives. `validation/compare_brands_ds004194.m` runs steps 1 and 2 for each participant, keeps the trials with one image (as they did), and tests each category against the other five, one-sided: more 50-200 Hz power, 0 to 600 ms, 5000 permutations, false discovery rate over each participant's contacts. Of their 36 selective contacts (d′ ≥ 0.5), iEEGLAB finds 10 selective for the same category; 8 of 19 at d′ ≥ 0.75 and 5 of 8 at d′ ≥ 1. The agreement follows the number of trials: 7 of 17 contacts in sub-p11 (72 trials per category), 3 of 5 in sub-p12 (48), 0 of 3 in sub-p13 (48) and 0 of 11 in sub-p14 (24). None of their 10 contacts selective for scrambled images (all in V1 to V3) is found, and buildings, scenes and scrambled images never stand above the other five. iEEGLAB finds 67 selective contacts that are not on their list, 56 of them on sub-p11's high-density grid, for faces, bodies and objects.

The two lists answer different questions. Their d′ compares the averaged responses with how much the average varies over time, so it does not depend on the number of trials; the contrast compares the difference with how much it varies over trials. In sub-p14, the category means differ by 1 to 2.5 dB with a standard error of about 1 dB at 24 trials: no category passes against the other five, although Welch's F over the six categories finds 8 contacts, 5 of them on their list. Selective in their sense means that the averaged response is largest for one category; in iEEGLAB's, that this difference is larger than the trial-to-trial variation.

## Adaptation to a repeated image

Half of the trials of this task show one image twice, 133 ms each, separated by 17, 33, 67, 133, 267 or 533 ms. The response to the second image is smaller than to the first, and Brands et al. (2024) report that it recovers as the gap grows. `validation/adaptation_brands_ds004194.m` tests this with a trend over conditions (`'values'`), for sub-p11 to sub-p14. It builds `E2`, one epoch per two-image trial: the trial's 50-200 Hz power minus that of a one-image 133 ms trial of the same category, both read from the onset of the second image. Then:

```matlab
S = ieeglab_contrast(E2, 'conditions', {'gap1', 'gap2', 'gap3', 'gap4', 'gap5', 'gap6'}, ...
    'values', log2([17 33 67 133 267 533]), 'window', [0 500], 'correct_time', 'mean', 'tail', 'positive');
```

`'values'` gives each condition a number and tests the least-squares slope over trials, with each condition's own variance and the Welch-Satterthwaite degrees of freedom (Welch, 1947), converted to z; with two conditions it is Welch's t. `'correct_time', 'mean'` tests each trial's mean over the window, one test per contact.

> **Expect.** The second response grows with the gap at 20 of the 25 visually responsive contacts of sub-p14 (24 trials per gap), and at 6 of 60 in the other three participants. On the same test where nothing depends on the gap (one half of the one-image trials minus the other, five random splits per participant), no contact passes the correction. Recovery (the area of the second response over that of the first, as in the authors' code, contacts pooled over participants) grows from 0.34 at 17 ms to 0.85 at 533 ms in V1 to V3, from 0.32 to 0.67 in VOTC and from 0.12 to 0.88 in LOTC.

As Brands et al. found, recovery grows with the gap. Their other two findings are not clear here. Pooled, V1 to V3 recover more than VOTC and LOTC (0.58 against 0.45 and 0.42, averaged over gaps), but 14 of the 17 V1 to V3 contacts are in sub-p14 and 34 of the 47 LOTC contacts in sub-p11: within sub-p14, the three areas recover alike (0.57, 0.51 and 0.53). At the 35 category-selective contacts, the preferred category recovers less (0.50 against 0.60), with a 95% interval of the difference from -0.24 to +0.01. The non-preferred category is chosen on the one-image trials of the other durations: chosen on the trials of the recovery, its first response would be smaller by chance and its recovery larger. A difference between areas or categories across participants needs a group model, which iEEGLAB does not provide.

## References

- Benjamini, Y., & Bogomolov, M. (2014). Selective inference on multiple families of hypotheses. *Journal of the Royal Statistical Society: Series B, 76*(1), 297-318.
- Brands, A. M., Devore, S., Devinsky, O., Doyle, W., Flinker, A., Friedman, D., Dugan, P., Winawer, J., & Groen, I. I. A. (2024). Temporal dynamics of short-term neural adaptation across human visual cortex. *PLOS Computational Biology, 20*(5), e1012161.
- Chung, E., & Romano, J. P. (2013). Exact and asymptotically robust permutation tests. *The Annals of Statistics, 41*(2), 484-507.
- Groen, I. I. A., Piantoni, G., Montenegro, S., Flinker, A., Devore, S., Devinsky, O., Doyle, W., Dugan, P., Friedman, D., Ramsey, N. F., Petridou, N., & Winawer, J. (2022). Temporal dynamics of neural responses in human visual cortex. *Journal of Neuroscience, 42*(40), 7562-7580.
- Maris, E., & Oostenveld, R. (2007). Nonparametric statistical testing of EEG- and MEG-data. *Journal of Neuroscience Methods, 164*(1), 177-190.
- Sassenhagen, J., & Draschkow, D. (2019). Cluster-based permutation tests of MEG/EEG data do not establish significance of effect latency or location. *Psychophysiology, 56*(6), e13335.
- Welch, B. L. (1947). The generalization of "Student's" problem when several different population variances are involved. *Biometrika, 34*(1-2), 28-35.
