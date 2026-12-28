
function [MSE, PRD, SSIM] = compute_mse_ssim(ecg_clean, ecg_noisy, ecg_corrected)

% Convert signals to column vectors
ecg_clean      = double(ecg_clean(:));
ecg_noisy      = double(ecg_noisy(:));
ecg_corrected  = double(ecg_corrected(:));

% Check signal lengths
if length(ecg_clean) ~= length(ecg_corrected) || ...
        length(ecg_clean) ~= length(ecg_noisy)
    error('All ECG signals must have the same length.');
end

% Remove samples containing invalid values
valid = isfinite(ecg_clean) & ...
    isfinite(ecg_noisy) & ...
    isfinite(ecg_corrected);

ref = ecg_clean(valid);
noisy = ecg_noisy(valid);
corrected = ecg_corrected(valid);

% Mean Squared Error
MSE = mean((ref - corrected).^2);

% Percentage Root-Mean-Square Difference
PRD = 100 * sqrt(sum((ref - corrected).^2) / sum(ref.^2));

% Structural Similarity Index
% Reshape signals into row vectors for SSIM
SSIM = ssim(corrected', ref');

end
