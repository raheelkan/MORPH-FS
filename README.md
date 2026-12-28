# MORPH-FS
Morphology Preserving Frequency Space Filtering for ECG Denoising
MORPH-FS (Morphology-Preserving Frequency-Space Filtering) is an ECG denoising framework designed to suppress noise while preserving diagnostically important cardiac morphology, particularly QRS complexes and R-peaks. The proposed approach combines frequency-domain filtering to eliminate periodic noise, robust R-peak detection using Pan-Tompkins combined with Matched Filtering for refinement of R-peaks, and two-dimensional non-local means (2D-NLM) filtering to exploit both temporal and morphological similarities across ECG beats. By prioritising the preservation of clinically relevant waveform characteristics alongside effective noise suppression, MORPH-FS aims to provide reliable ECG reconstruction under challenging noise conditions, including baseline wander, electrode motion, and muscle artefacts.


# RUN
To evaluate, just run MORPH_FS_MAIN.m

# Note: 

Sample signals from MIT's Noise Stress database have been pre-loaded in the *.mat file but the downloadAndDecode.m has also been provided in utils to decode signals from the database.
