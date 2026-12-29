# MORPH-FS
Morphology Preserving Frequency Space Filtering for ECG Denoising
MORPH-FS (Morphology-Preserving Frequency-Space Filtering) is an ECG denoising framework designed to suppress noise while preserving diagnostically important cardiac morphology, particularly QRS complexes and R-peaks. The proposed approach combines frequency-domain filtering to eliminate periodic noise, robust R-peak detection using Pan-Tompkins combined with Matched Filtering for refinement of R-peaks, and two-dimensional non-local means (2D-NLM) filtering to exploit both temporal and morphological similarities across ECG beats. By prioritising the preservation of clinically relevant waveform characteristics alongside effective noise suppression, MORPH-FS aims to provide reliable ECG reconstruction under challenging noise conditions, including baseline wander, electrode motion, and muscle artefacts.


# RUN
To evaluate, downlaod the required signals (*.dat) from arrhythmia and noise stress databases and run MORPH_FS_MAIN.m

# Note: 

decode212.m and decode16.m have been provided to decode signals from these databases.
