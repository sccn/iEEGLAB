# Laplacian, basis profile curves and phase consistency (ds004696)

Three analyses on the full recording of ds004696 sub-02 (stereo-EEG): the Laplacian reference, which keeps each contact's local activity; basis profile curves, the few response shapes that the stimulation sites evoke at one contact; and phase consistency, with whether power rises too. Install iEEGLAB first ([Installation](https://github.com/sccn/iEEGLAB#installation)). Laplacian, basis profile curves and phase consistency are in the development version (clone the repository) until the next release.

## Data

### 1. Import and preprocess

Steps 1, 2 and 4 of the [sEEG page](1-sEEG-CCEP-ds004696.md), with the full recording: **iEEGLAB > Import raw recording**, **Load electrode coordinates and events**, **Preprocess iEEG data**. Go back to this dataset in the **Datasets** menu before steps 2 and 3.

> **Expect.** 198 contacts, 627 epochs, 57 stimulation sites.

```matlab
EEGpre = EEG;   % the preprocessed dataset
```

## Laplacian reference

### 2. Laplacian

**iEEGLAB > iEEG re-referencing**: *Laplacian, each contact minus its neighbours (Li et al., 2018)*, keep the defaults, then **iEEGLAB > CCEP analysis** with its defaults.

> **Expect.** 197 channels, named after their contact: 159 minus the mean of their two neighbours, 38 at the end of a lead (or next to a bad contact) minus their one neighbour. ROP4 is left out: ROP3 and ROP5 are bad. Of all site-contact pairs, 1813 of 11022 respond (16%), against 5913 of 11172 (53%) with the common average (the window counts only the sites with enough trials): the Laplacian also removes what neighbouring contacts share, so fewer, more local responses remain.

```matlab
EEG = pop_ieeglab_reref(EEGpre, 'method', 'laplacian');
EEG = ieeglab_stats_subject(EEG, struct('run_n1', false, 'run_crp', true, 'run_matrix', true, 'matrix_source', 'crp'));
```

## Basis profile curves

Which stimulation sites evoke the same response shape at one contact, and what those shapes are (Miller et al., 2021). Window, baseline and the rule for the number of curves are those of the authors' code.

### 3. Common average

Back to the preprocessed dataset, **iEEGLAB > iEEG re-referencing**: *Common average (all good channels)*.

```matlab
EEG = pop_ieeglab_reref(EEGpre, 'method', 'car');
```

### 4. Basis profile curves

**iEEGLAB > Basis profile curves of one channel (CCEP)**: *Recording channel* LP6, keep the rest.

> **Expect.** 618 trials from 56 stimulation sites, 3 curves, 49 sites assigned (11, 18 and 20). Curves 2 and 3 peak at 127 and 123 ms, and 35 of their 38 sites have a signal-to-noise above 0 (p < 0.05, uncorrected). Curve 1 peaks at 48 ms and holds 11 left-hemisphere sites: one of them, LP10-LP9 on the lead of LP6, has the largest signal-to-noise of all sites, and none of the other ten reaches p < 0.05. The grouping does not change with the random seed. It takes about half a minute, longer on a busy computer.

![Basis profile curves](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/N2_bpc.png)

```matlab
EEG = pop_ieeglab_bpc(EEG, 'channel', 'LP6');
EEG.ieeglab.bpc.per_site                              % one row per site
```

## Phase consistency across trials

Does the phase of the ongoing activity align after the pulse, and does power rise with it? A phase reset aligns the phases without raising power; a response added to the ongoing activity raises both (Sauseng et al., 2007). Phase consistency is measured as inter-trial coherence and as pairwise phase consistency (Vinck et al., 2010). Phases that align without a significant change of power do not prove a reset: a response too weak for its power to be detected looks the same.

### 5. Phase consistency

**iEEGLAB > Phase consistency across trials (ITPC)** on the common average: stimulation site ROP1-ROP2, *Frequencies* `4:2:12`, *Band tested* `4 12`, *Window tested* `100 500`, the rest as it is.

> **Expect.** 24 epochs, 196 contacts tested (not ROP1 and ROP2). Phase consistency rises at 142; at 66 of them without a significant change of power (blue). The figure shows RQ5, the largest rise. In panel D the blue contacts are the weak end of the same cloud, most with a small increase of power: here they are better explained by weak evoked responses than by a phase reset.

![Phase consistency](https://raw.githubusercontent.com/sccn/iEEGLAB/main/tutorial/images/walkthrough/N3_phase.png)

```matlab
EEG = pop_ieeglab_phase(EEG, 'condition', 'ROP1-ROP2', 'freqs', 4:2:12, 'band', [4 12], 'window', [100 500]);
EEG.ieeglab.phase.phase_only                          % per contact
```

## References

- Li, G., Jiang, S., Paraskevopoulou, S. E., Wang, M., Xu, Y., Wu, Z., Chen, L., Zhang, D., & Schalk, G. (2018). Optimal referencing for stereo-electroencephalographic (SEEG) recordings. *NeuroImage, 183*, 327-335.
- Miller, K. J., Müller, K.-R., & Hermes, D. (2021). Basis profile curve identification to understand electrical stimulation effects in human brain networks. *PLOS Computational Biology, 17*(9), e1008710.
- Sauseng, P., Klimesch, W., Gruber, W. R., Hanslmayr, S., Freunberger, R., & Doppelmayr, M. (2007). Are event-related potential components generated by phase resetting of brain oscillations? A critical discussion. *Neuroscience, 146*(4), 1435-1444.
- Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. A. (2010). The pairwise phase consistency: A bias-free measure of rhythmic neuronal synchronization. *NeuroImage, 51*(1), 112-122.
