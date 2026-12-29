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
