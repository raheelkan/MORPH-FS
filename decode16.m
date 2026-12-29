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
