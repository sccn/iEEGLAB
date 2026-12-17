# iEEGLAB documentation

iEEGLAB is an EEGLAB plugin for intracranial EEG (stereo-EEG and ECoG), with a focus on cortico-cortical evoked
potentials (CCEP) from single-pulse electrical stimulation. Installation, the menus and functions, validation and
references are in the [README](https://github.com/sccn/iEEGLAB#readme).

The tutorials go step by step through the EEGLAB menus. Each step gives what you should get, the window or figure that
opens, and the same step from the command line.

| Tutorial | Data | What it covers |
|---|---|---|
| [sEEG: cortico-cortical evoked potentials](1-sEEG-CCEP-ds004696.md) | ds004696 sub-02: an extract ships with the plugin, or the full recording from OpenNeuro | Import, coordinates, brain surfaces, preprocessing, CARLA, CRP, connectivity matrix, time-frequency power, spectrum, bipolar montage |
| [ECoG: cortico-cortical evoked potentials](2-ECoG-CCEP-ds004080.md) | ds004080 sub-ccepAgeUMCU02: an extract ships with the plugin, or one run from OpenNeuro | The same on fsaverage, with the common average and the N1 |
| [FieldTrip tutorial data](3-FieldTrip-tutorial-data.md) | FieldTrip's SubjectUCI29 (205 MB download) | FieldTrip epochs, common average of the grids, bipolar depth leads, high-frequency activity tested against baseline, the comparison with FieldTrip |
| [Re-referencing compared](4-Re-referencing-compared.md) | ds004696 sub-02, full recording | Six re-referencing schemes against the published CRP of this participant |
| [CARLA on its authors' data](5-CARLA-ds004977.md) | ds004977 sub-1, run 2 (304 MB download) | CARLA with its authors' settings on the recording of their Figure 5, against the common average of all good channels |
| [Laplacian, basis profile curves, phase](6-Laplacian-profile-curves-phase.md) | ds004696 sub-02, full recording | The Laplacian reference, basis profile curves of one contact, phase consistency across trials and power |
| [Condition contrasts](7-Condition-contrasts-ds004194.md) | ds004194 sub-p12, four runs (165 MB download) | A visual task: faces against buildings at every contact, evoked responses, high-frequency activity and time-frequency power, with permutation statistics; against FieldTrip |
| [Heartbeat-evoked responses with BrainBeats](8-Heartbeat-evoked-responses-ds004696.md) | ds004696 sub-07, the resting stretch (1.3 GB download) | Stereo-EEG with its ECG on to BrainBeats: HEP, HRSP and HRPC of every bipolar pair against surrogate heartbeats, and how to tell a neural response from the QRS complex or arterial pulsation |
| [Entropy and aperiodic activity with ASCENT](9-Entropy-aperiodic-ASCENT-ds003848.md) | ds003848 RESP0521 and RESP0699, scored NREM and REM intervals of one night (about 8 GB download) | Fuzzy entropy and the aperiodic exponent (knee fit, and 30 to 45 Hz) of every ECoG contact with the ASCENT plugin, NREM against REM sleep, and why both measures see one spectral change |

Each page also opens from **Help > iEEGLAB documentation** in EEGLAB. The same steps, with a checklist, are in
`iEEGLAB_GUI_walkthrough.html` in the plugin folder (also in that menu), and the first two tutorials as one script in
[`ieeglab_tutorial.m`](https://github.com/sccn/iEEGLAB/blob/main/ieeglab_tutorial.m).

These pages are copied from the `docs/` folder of the [repository](https://github.com/sccn/iEEGLAB/tree/main/docs);
edit them there.
