function [ecg_noisy, noise_mix, actual_snr] = ...
    add_mixed_noise(ecg_clean, EM, BW, MA, target_snr_db)

% Convert to column vectors
ecg_clean = ecg_clean(:);
N = length(ecg_clean);

% Prepare noise signals: match length and remove DC
noises = {EM(:), BW(:), MA(:)};
noise_norm = zeros(N, 3);

for k = 1:3
    x = noises{k};

    % Repeat if shorter, truncate if longer
    if length(x) < N
        x = repmat(x, ceil(N/length(x)), 1);
    end

    x = x(1:N);

    % Remove DC and normalize to unit power
    x = x - mean(x);
    noise_norm(:,k) = x / sqrt(mean(x.^2));
end

% Equal-power mixture
noise_mix = sum(noise_norm, 2) / sqrt(3);

% Scale mixture to achieve target SNR
signal_power = mean(ecg_clean.^2);
mixture_power = mean(noise_mix.^2);

target_noise_power = signal_power / ...
    (10^(target_snr_db/10));

noise_mix = noise_mix * ...
    sqrt(target_noise_power / mixture_power);

% Generate noisy ECG
ecg_noisy = ecg_clean + noise_mix;

% Verify SNR
actual_snr = 10*log10( ...
    mean(ecg_clean.^2) / mean(noise_mix.^2));

end