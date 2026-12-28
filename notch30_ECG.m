function y = notch30_ECG(x, fs, f0, Q)
% NOTCH30_ECG  Zero-phase second-order IIR notch filter for ECG.
%   y = notch30_ECG(x, fs)          removes 30 Hz with Q = 35
%   y = notch30_ECG(x, fs, f0, Q)   other notch frequency (Hz) or Q
% Higher Q gives a narrower notch. y has the same size as x.
% Requires Signal Processing Toolbox (filtfilt).

    if nargin < 3 || isempty(f0), f0 = 30; end
    if nargin < 4 || isempty(Q),  Q  = 35; end
    assert(f0 > 0 && f0 < fs/2, 'f0 must lie between 0 and fs/2.');

    w0 = 2*pi*f0/fs;
    r  = 1 - w0/(2*Q);                 % pole radius
    b  = [1, -2*cos(w0), 1];           % zeros on the unit circle at f0
    a  = [1, -2*r*cos(w0), r^2];
    b  = b * sum(a)/sum(b);            % unit gain at DC

    y = reshape(filtfilt(b, a, double(x(:))), size(x));  % no phase shift
end
