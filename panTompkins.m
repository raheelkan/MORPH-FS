function [rpeaks, info] = panTompkins(x, fs, varargin)
% PANTOMPKINS  R-peak detection in a noisy ECG (Pan-Tompkins algorithm).
%
%   rpeaks         = panTompkins(x, fs)
%   [rpeaks, info] = panTompkins(x, fs, 'Name', Value, ...)
%
% Stages (Pan & Tompkins, IEEE Trans. Biomed. Eng. 32(3):230-236, 1985):
%   1. band-pass filter, 5-15 Hz (zero-phase Butterworth)
%   2. five-point derivative            y(n) = (-x(n-2) -2x(n-1) +2x(n+1) +x(n+2))*fs/8
%   3. squaring
%   4. moving-window integration (150 ms)
%   5. decision rules on every local maximum of the integrated signal:
%        - adaptive signal/noise peak estimates and thresholds, kept for both
%          the integrated signal (I) and the band-passed signal (F)
%        - 200 ms refractory period
%        - T-wave rejection: a candidate within 360 ms of the previous beat is
%          discarded if its maximum slope is below half of the previous beat's
%        - search-back: if no beat is found within 166 % of the average RR
%          interval, the largest rejected candidate above half the threshold
%          is accepted
%        - (optional, off by default) thresholds are halved while the rhythm
%          is irregular
%   6. every accepted beat is placed on the largest |band-passed| sample next
%      to the integration peak, which is the R-peak position
%
% All filters are zero-phase (filtfilt, centred moving window), so the
% detections need no group-delay compensation.
%
% Inputs
%   x   : 1-D ECG, any polarity (noisy signals are fine)
%   fs  : sampling frequency in Hz
%
% Name-value options (defaults in brackets)
%   'Band'          pass band in Hz; the upper edge is limited to 0.45*fs  [5 15]
%   'WindowMs'      moving-window integration length                       [150]
%   'RefractoryMs'  refractory period                                      [200]
%   'TWaveMs'       T-wave discrimination interval                         [360]
%   'LearnSec'      length of the initial learning phase                   [2]
%   'RefineMs'      half-width of the R-peak refinement window             [80]
%   'ThresholdFactor'   threshold = noisePeak + f*(signalPeak - noisePeak).
%                       The paper uses f = 0.25; 0.4 gives far fewer false
%                       detections at very low SNR (-6 dB)                 [0.4]
%   'IrregularHalving'  original rule that halves the thresholds while the
%                       RR intervals are irregular. Off by default: at low
%                       SNR the false detections make the rhythm look
%                       irregular, which lowers the thresholds further and
%                       produces even more false detections               [false]
%   (panTompkins(x, fs, 'ThresholdFactor', 0.25, 'IrregularHalving', true)
%    gives the original paper's rules.)
%
% Outputs
%   rpeaks : sorted column vector of R-peak sample indices
%   info   : struct with the intermediate signals and decisions
%              .bandpassed, .derivative, .mwi   (N x 1 each)
%              .candidates   locations of all local maxima of .mwi
%              .accepted     indices into .candidates that were accepted
%              .thresholdI, .thresholdF   final thresholds
%
% Requires: Signal Processing Toolbox (butter, filtfilt, findpeaks).
%
% Example:
%   rpeaks = panTompkins(noisyECG, 360);
%   plot(noisyECG); hold on; plot(rpeaks, noisyECG(rpeaks), 'ro');

    %% ---- options and input checks -------------------------------------
    p = inputParser;
    addParameter(p, 'Band',         [5 15]);
    addParameter(p, 'WindowMs',     150);
    addParameter(p, 'RefractoryMs', 200);
    addParameter(p, 'TWaveMs',      360);
    addParameter(p, 'LearnSec',     2);
    addParameter(p, 'RefineMs',     80);
    addParameter(p, 'ThresholdFactor',  0.4);
    addParameter(p, 'IrregularHalving', false);
    parse(p, varargin{:});
    o = p.Results;

    validateattributes(x,  {'numeric'}, {'vector','real','finite'});
    validateattributes(fs, {'numeric'}, {'scalar','positive'});
    x = double(x(:));
    N = numel(x);
    x = x - median(x);

    refr = max(1, round(o.RefractoryMs/1000*fs));   % samples
    tw   = round(o.TWaveMs/1000*fs);
    h    = max(1, round(o.RefineMs/1000*fs));
    w    = max(1, round(o.WindowMs/1000*fs));

    %% ---- 1-4. filtering chain ------------------------------------------
    band = [o.Band(1), min(o.Band(2), 0.45*fs)];
    [b, a] = butter(2, band/(fs/2), 'bandpass');
    bp  = filtfilt(b, a, x);                          % 1. band-pass
    d   = conv(bp, [1; 2; 0; -2; -1]/8*fs, 'same');   % 2. derivative (zero-phase)
    sq  = d.^2;                                       % 3. squaring
    mwi = movmean(sq, w);                             % 4. moving-window integration

    %% ---- candidate peaks -------------------------------------------------
    [pk, loc] = findpeaks(mwi, 'MinPeakDistance', refr);
    pk = pk(:);  loc = loc(:);
    K  = numel(pk);

    info = struct('bandpassed', bp, 'derivative', d, 'mwi', mwi, ...
                  'candidates', loc, 'accepted', zeros(0,1), ...
                  'thresholdI', NaN, 'thresholdF', NaN);
    if K == 0
        rpeaks = zeros(0, 1);
        return
    end

    % for every candidate: R position, band-passed amplitude, maximum slope
    r  = zeros(K, 1);   pf = zeros(K, 1);   sl = zeros(K, 1);
    for k = 1:K
        i1 = max(1, loc(k) - h);   i2 = min(N, loc(k) + h);
        [pf(k), j] = max(abs(bp(i1:i2)));
        r(k)  = i1 + j - 1;
        sl(k) = max(abs(d(i1:i2)));
    end

    %% ---- learning phase (initial signal / noise peak estimates) ------------
    L = min(N, max(w, round(o.LearnSec*fs)));
    st.spki = 0.25*max(mwi(1:L));          st.npki = 0.5*mean(mwi(1:L));
    st.spkf = 0.25*max(abs(bp(1:L)));      st.npkf = 0.5*mean(abs(bp(1:L)));
    st.acc       = zeros(0, 1);            % accepted candidate indices
    st.rrHist    = zeros(0, 1);            % last 8 RR intervals
    st.rrReg     = zeros(0, 1);            % last 8 RR intervals within 92-116 %
    st.rrAvg1    = fs;
    st.rrAvg2    = fs;
    st.irregular = false;
    st.fac       = o.ThresholdFactor;
    st.halve     = logical(o.IrregularHalving);
    st = updateThr(st);

    %% ---- decision rules ---------------------------------------------------------
    for k = 1:K
        % (a) search-back if the current gap since the last beat is too long
        st = searchBack(st, k-1, r(k), r, pk, pf, refr);

        % (b) classify the current candidate
        isQRS = pk(k) > st.thrI && pf(k) > st.thrF;
        if isQRS && ~isempty(st.acc)
            last = st.acc(end);
            gap  = r(k) - r(last);
            if gap < refr
                isQRS = false;                      % refractory period
            elseif gap < tw && sl(k) < 0.5*sl(last)
                isQRS = false;                      % T wave
            end
        end

        if isQRS
            st = registerBeat(st, k, r, pk, pf, 0.125);
        else
            st.npki = 0.125*pk(k) + 0.875*st.npki;
            st.npkf = 0.125*pf(k) + 0.875*st.npkf;
        end
        st = updateThr(st);
    end
    st = searchBack(st, K, N, r, pk, pf, refr);     % missed beat at the very end

    %% ---- outputs -------------------------------------------------------------------
    rpeaks = unique(r(st.acc));
    info.accepted   = st.acc;
    info.thresholdI = st.thrI;
    info.thresholdF = st.thrF;
end

%% ---------- local helpers ----------
function st = updateThr(st)
    st.thrI = st.npki + st.fac*(st.spki - st.npki);
    st.thrF = st.npkf + st.fac*(st.spkf - st.npkf);
    if st.halve && st.irregular          % irregular rhythm: be more sensitive
        st.thrI = 0.5*st.thrI;
        st.thrF = 0.5*st.thrF;
    end
end

function st = registerBeat(st, k, r, pk, pf, wgt)
    % wgt = weight of the new peak in the running signal-peak estimates
    % (0.125 for a regular detection, 0.25 for a search-back detection)
    st.spki = wgt*pk(k) + (1-wgt)*st.spki;
    st.spkf = wgt*pf(k) + (1-wgt)*st.spkf;
    if ~isempty(st.acc)
        rr = r(k) - r(st.acc(end));
        st.rrHist = [st.rrHist; rr];
        st.rrHist = st.rrHist(max(1, end-7):end);
        if rr >= 0.92*st.rrAvg2 && rr <= 1.16*st.rrAvg2
            st.rrReg = [st.rrReg; rr];
            st.rrReg = st.rrReg(max(1, end-7):end);
        end
        st.rrAvg1 = mean(st.rrHist);
        if ~isempty(st.rrReg)
            st.rrAvg2 = mean(st.rrReg);
        else
            st.rrAvg2 = st.rrAvg1;
        end
        st.irregular = numel(st.rrHist) >= 8 && ...
                       (st.rrAvg1 < 0.92*st.rrAvg2 || st.rrAvg1 > 1.16*st.rrAvg2);
    end
    st.acc(end+1, 1) = k;
end

function st = searchBack(st, kUpper, tNow, r, pk, pf, refr)
    % If no beat was found for more than 166 % of the average RR interval,
    % accept the largest earlier candidate that passed the lower thresholds.
    if isempty(st.acc), return; end
    last = st.acc(end);
    if (tNow - r(last)) <= 1.66*st.rrAvg2, return; end
    c = (last+1:kUpper).';
    c = c(r(c) - r(last) > refr & pk(c) > st.thrI/2 & pf(c) > st.thrF/2);
    if isempty(c), return; end
    [~, j] = max(pk(c));
    st = registerBeat(st, c(j), r, pk, pf, 0.25);
    st = updateThr(st);
end
