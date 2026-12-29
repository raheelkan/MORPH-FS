
clear;
clc;
close all;

%% Load the previously downloaded noise components
load(fullfile('ECG_Denoising_allSignals.mat'));

%% Physical calibration
Fs = 360;
gain = 200;
adcZero = 1024;

% Original clean ECG
ecg_clean = (ecg_clean - adcZero)/gain;

% Offset-corrected noisy ECG (0 dB example)
% ecg_noisy = (ecg_plus6_corrected - adcZero)/gain;

duration = 300;
retain = duration*Fs;
ecg_clean = ecg_clean(1:retain);
% ecg_noisy = ecg_noisy(1:retain);



%% Add noise (Custom)
% % Uncomment if you want to add custom noise from Noise Stress DB

EM = (em - adcZero)/gain; % ECG in mV
MA = (ma - adcZero)/gain; % ECG in mV
BW = (bw - adcZero)/gain; % ECG in mV
% ecg_clean = (ecg_clean - adcZero)/gain; % ECG in mV
tgt_snr = 0;
[ecg_noisy, noise_mix, actual_snr] = add_mixed_noise(ecg_clean, MA, MA, MA, tgt_snr);


%% Apply Notch Filter on Noisy ECG
ecg_noisy = notch30_ECG(ecg_noisy, Fs);%, f0, Q)

%% Perform Filtering: 
dos = 0.4;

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

