
clear;
clc;
close all;

%% Extract 600-second segment: 5th to 11th minute

Fs = 360;

startIdx = 5*60*Fs;
endIdx   = 11*60*Fs;

% Format 212
[ecg_clean, ~] = decode212('mitdb/118.dat');


[bw, ~] = decode212('nstdb/bw.dat');
[ma, ~] = decode212('nstdb/ma.dat');
[em, ~] = decode212('nstdb/em.dat');


ecg_clean = ecg_clean(startIdx+1:endIdx);

%% Physical calibration
Fs = 360;
gain = 200;
adcZero = 1024;

% Original clean ECG
ecg_clean = (ecg_clean - adcZero)/gain;

%% Add noise (Custom)
% % Uncomment if you want to add custom noise from Noise Stress DB

EM = (em - adcZero)/gain; % ECG in mV
MA = (ma - adcZero)/gain; % ECG in mV
BW = (bw - adcZero)/gain; % ECG in mV
% ecg_clean = (ecg_clean - adcZero)/gain; % ECG in mV
tgt_snr = 0;
[ecg_noisy, noise_mix, actual_snr] = add_mixed_noise(ecg_clean, EM, MA, BW, tgt_snr);

duration = 300;
retain = duration*Fs;
ecg_clean = ecg_clean(1:retain);
ecg_noisy = ecg_noisy(1:retain);

%% Apply Notch Filter on Noisy ECG
ecg_noisy = notch30_ECG(ecg_noisy, Fs);%, f0, Q)

%% Perform Filtering: 
dos = 0.15;

[ecg_corrected, B, Bf, info] = periodicNLM_ECG_PanTompkins(ecg_noisy, Fs, 21, 7, dos);

[MSE, PRD, SSIM] = compute_mse_ssim(ecg_clean, ecg_noisy, ecg_corrected)

%% Plots

% 5 second ECG plot
duration = 300; % seconds
N = duration * Fs;
t = (0:N-1)/Fs;
figure;
plot(t, ecg_clean(1:N), 'r', 'LineWidth', 1);
hold on
plot(t, ecg_noisy(1:N)*1.01, 'g', 'LineWidth', 1);
plot(t, ecg_corrected(1:N), 'b', 'LineWidth', 1);
legend('clean', 'noisy', 'corrected')

xlabel('Time (s)');
ylabel('Amplitude (mV)');
title('ECG Signal (MLII) - 5 Seconds');
grid on;
% xlim([0 5]);


%% Visualize the noisy and filtered images:

figure;

subplot(1,3,1);
imagesc(B);
axis image;
colorbar;
title('Original beat image');

subplot(1,3,2);
imagesc(Bf);
axis image;
colorbar;
title('Filtered beat image');

subplot(1,3,3);
imagesc(Bf-B);
axis image;
colorbar;
title('Filtering residual');

