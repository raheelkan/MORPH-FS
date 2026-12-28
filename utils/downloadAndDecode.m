
clear;
clc;
close all;

%% Extract 600-second segment: 5th to 11th minute

Fs = 360;

startIdx = 5*60*Fs;
endIdx   = 11*60*Fs;

% Format 212
[ecg_clean, ~] = decode212('mitdb/118.dat');

[ecg_plus6, ~] = decode212('mitdb/118e06.dat');
[ecg_plus12, ~] = decode212('mitdb/118e12.dat');
[ecg_plus24, ~] = decode212('mitdb/118e24.dat');

[bw, ~] = decode212('nstdb/bw.dat');
[ma, ~] = decode212('nstdb/ma.dat');
[em, ~] = decode212('nstdb/em.dat');

% Format 16
[ecg_minus6, ~] = decode16('mitdb/118e_6.dat');
[ecg_0db, ~] = decode16('mitdb/118e00.dat');

%% Extract required segment

signals = {'ecg_clean', 'ecg_minus6', 'ecg_0db', ...
    'ecg_plus6', 'ecg_plus12', 'ecg_plus24', ...
    'bw', 'ma', 'em'};

for k = 1:length(signals)
    x = eval(signals{k});
    eval([signals{k} ' = x(startIdx+1:endIdx);']);
end

t_segment = (startIdx+1:endIdx)'/Fs;

%% Record-specific DC offset correction

% Original recording minutes 7-9 correspond to:
% Samples 2*60*Fs+1 : 4*60*Fs in the extracted segment.
% This interval is noise-free in the NSTDB records.

cleanIdx = 2*60*Fs+1 : 4*60*Fs;

% NSTDB records to be corrected
noisySignals = {'ecg_minus6', 'ecg_0db', ...
    'ecg_plus6', 'ecg_plus12', 'ecg_plus24'};

% Store estimated offsets
offsets = zeros(length(noisySignals),1);

for k = 1:length(noisySignals)

    x = eval(noisySignals{k});

    % Estimate record-specific DC offset using the clean interval
    offsets(k) = median(x(cleanIdx) - ecg_clean(cleanIdx));

    % Correct the entire six-minute signal
    x_corrected = x - offsets(k);

    % Store corrected signal separately
    eval([noisySignals{k} '_corrected = x_corrected;']);

end

%% Display estimated offsets

fprintf('\n--- Record-specific DC offset correction ---\n\n');

for k = 1:length(noisySignals)

    fprintf('%-12s : %8.1f counts\n', ...
        noisySignals{k}, offsets(k));

end

%% Save all signals and correction information

save('ECG_Denoising_allSignals.mat', ...
    'ecg_clean', ...
    'ecg_minus6', 'ecg_0db', ...
    'ecg_plus6', 'ecg_plus12', 'ecg_plus24', ...
    'ecg_minus6_corrected', 'ecg_0db_corrected', ...
    'ecg_plus6_corrected', 'ecg_plus12_corrected', ...
    'ecg_plus24_corrected', ...
    'bw', 'ma', 'em', ...
    'offsets', 'noisySignals', ...
    't_segment', 'Fs');

%% Local function: decode first channel of WFDB format 212

function [ch1, ch2] = decode212(filename)

fid = fopen(filename, 'rb', 'ieee-le');

if fid == -1
    error('Could not open file: %s', filename);
end

raw = fread(fid, Inf, '*uint8');
fclose(fid);

if mod(length(raw), 3) ~= 0
    error('Invalid format 212 file size.');
end

b0 = double(raw(1:3:end));
b1 = double(raw(2:3:end));
b2 = double(raw(3:3:end));

% Decode two interleaved 12-bit samples
s1 = b0 + 256 * mod(b1, 16);
s2 = b2 + 256 * floor(b1 / 16);

% Convert unsigned 12-bit to signed 12-bit
s1(s1 >= 2048) = s1(s1 >= 2048) - 4096;
s2(s2 >= 2048) = s2(s2 >= 2048) - 4096;

ch1 = s1(:);
ch2 = s2(:);

end

%% Local function: decode WFDB format 16

function [ch1, ch2] = decode16(filename)

fid = fopen(filename, 'rb', 'ieee-le');

if fid == -1
    error('Could not open file: %s', filename);
end

raw = fread(fid, Inf, 'int16=>double');
fclose(fid);

if mod(length(raw), 2) ~= 0
    error('Invalid format 16 file size.');
end

ch1 = raw(1:2:end);
ch2 = raw(2:2:end);

end
