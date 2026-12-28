function [rpeaks, info] = refineRpeaksMF(x, fs, rpeaks0, varargin)
% REFINERPEAKSMF  Matched-filter + rhythm-constrained refinement of R-peaks.
%
%   rpeaks         = refineRpeaksMF(x, fs, rpeaks0)
%   [rpeaks, info] = refineRpeaksMF(x, fs, rpeaks0, 'Name', Value, ...)
%
% Second detection pass for very noisy ECGs. It starts from a first set of
% R-peaks (for example from panTompkins) and
%   1. builds a QRS template as the median of the signal around those peaks
%      (the median of many beats is far less noisy than a single beat),
%   2. correlates the whole signal with the template (matched filter, the
%      optimal linear detector in noise) and converts the output to a robust
%      z-score,
%   3. takes all local maxima of the z-score as candidates and selects the
%      best sequence of beats by dynamic programming: every selected beat
%      earns (z - MinScore), every RR interval pays RhythmWeight*ln^2(RR/RRref)
%      where RRref is the local median RR of the previous peak set,
%   4. repeats 1-3 with the new peaks ('Iterations' times) so the template
%      gets cleaner as the peak set improves.
%
% Noisy stretches (muscle bursts, electrode motion) are first turned down to
% the typical noise level of the record. Quiet stretches are not amplified.
% The detection uses this scaled copy only; x itself is not modified.
%
% Inputs
%   x        : 1-D ECG, baseline wander already removed. It must NOT be
%              band-passed if you want the template to keep the full QRS shape.
%   fs       : sampling frequency (Hz)
%   rpeaks0  : initial R-peak sample indices (at least 5 are needed)
%
% Name-value options (defaults in brackets)
%   'Iterations'    template / detection rounds                          [2]
%   'HalfWidthMs'   template half-width around the R-peak                [100]
%   'MinScore'      z-score a beat must exceed to be worth including      [2.5]
%   'RhythmWeight'  strength of the RR-regularity prior; lower it for
%                   records with many ectopic beats / arrhythmia          [4]
%   'CandidateZ'    smallest z-score considered as a candidate            [1]
%   'RefractoryMs'  minimum distance between two beats                    [200]
%   'Attenuate'     turn noisy stretches down before matching             [true]
%
% Outputs
%   rpeaks : sorted column vector of refined R-peak sample indices
%   info   : struct with .template (last template), .z (matched-filter
%            z-score of the last round, N x 1), .candidates, .selected
%            (indices into .candidates) and .iterations (rounds actually run)
%
% Requires: Signal Processing Toolbox (findpeaks).
%
% Example:
%   rp0 = panTompkins(xb, 360);
%   rp  = refineRpeaksMF(xb, 360, rp0);

    %% ---- options and input checks -------------------------------------
    p = inputParser;
    addParameter(p, 'Iterations',   2);
    addParameter(p, 'HalfWidthMs',  100);
    addParameter(p, 'MinScore',     2.5);
    addParameter(p, 'RhythmWeight', 4);
    addParameter(p, 'CandidateZ',   1);
    addParameter(p, 'RefractoryMs', 200);
    addParameter(p, 'Attenuate',    true);
    parse(p, varargin{:});
    o = p.Results;

    validateattributes(x,  {'numeric'}, {'vector','real','finite'});
    validateattributes(fs, {'numeric'}, {'scalar','positive'});
    x  = double(x(:));
    N  = numel(x);
    xn = x - median(x);
    if o.Attenuate
        xn = attenuateBursts(xn, fs);
    end

    hh   = max(2, round(o.HalfWidthMs/1000*fs));
    refr = max(1, round(o.RefractoryMs/1000*fs));

    r    = unique(double(rpeaks0(:)));
    info = struct('template', [], 'z', [], 'candidates', zeros(0,1), ...
                  'selected', zeros(0,1), 'iterations', 0);

    %% ---- template -> matched filter -> dynamic programming ----------------
    for it = 1:o.Iterations
        ok = r(r-hh >= 1 & r+hh <= N);
        if numel(ok) < 5, break; end

        S = zeros(numel(ok), 2*hh+1);
        for k = 1:numel(ok)
            S(k, :) = xn(ok(k)-hh : ok(k)+hh).';
        end
        t  = median(S, 1).';                  % median beat
        t  = t - mean(t);
        nt = norm(t);
        if nt == 0, break; end
        t  = t / nt;

        s  = conv(xn, flipud(t), 'same');     % correlation with the template
        ms = median(s);
        sc = 1.4826*median(abs(s - ms));      % robust std of the matched-filter output
        if sc == 0, break; end
        z  = (s - ms) / sc;

        [zc, cand] = findpeaks(z, 'MinPeakDistance', refr, 'MinPeakHeight', o.CandidateZ);
        cand = cand(:);  zc = zc(:);
        if isempty(cand), break; end

        sel = selectBeats(cand, zc, r, refr, o.MinScore, o.RhythmWeight);
        r   = cand(sel);

        info.template   = t;
        info.z          = z;
        info.candidates = cand;
        info.selected   = sel;
        info.iterations = it;
    end

    rpeaks = unique(r);
end

%% ---------- local helpers ----------
function xn = attenuateBursts(x, fs)
    % Turn stretches that are noisier than typical down to the typical noise
    % level (robust local scale from the running median of |x|). Quiet
    % stretches are left untouched, so P and T waves are never amplified.
    wl = max(3, round(2*fs));
    s  = movmedian(abs(x), wl) / 0.6745;
    ref = median(s);
    if ref == 0
        xn = x;
        return
    end
    g  = min(1, ref ./ max(s, 1e-12*max(s)));
    xn = x .* g;
end

function sel = selectBeats(cand, zc, rPrev, refr, z0, gamma)
    % Best beat sequence by dynamic programming (indices into cand).
    K  = numel(cand);
    rp = unique(rPrev(:));
    if numel(rp) < 3
        sel = (1:K).';
        return
    end

    % local reference RR interval, from the previous peak set
    rr0   = diff(rp);
    mid   = (rp(1:end-1) + rp(2:end)) / 2;
    rrLoc = movmedian(rr0, min(11, numel(rr0)));
    rref  = interp1(mid, rrLoc, min(max(cand, mid(1)), mid(end)));
    rref  = rref(:);

    best = -inf(K, 1);   prev = zeros(K, 1);      % prev = 0: chain starts here
    pm   = -inf(K, 1);   pa   = zeros(K, 1);      % running max of best, and where
    pen3 = gamma * log(3)^2;                      % cost of a gap longer than 3 RR

    for i = 1:K
        best(i) = zc(i) - z0;
        lo = find(cand >= cand(i) - 3*rref(i), 1, 'first');   % window of 3 RR

        if lo < i
            j   = (lo:i-1).';
            rr  = cand(i) - cand(j);
            use = rr >= refr;
            if any(use)
                j = j(use);  rr = rr(use);
                v = best(j) + zc(i) - z0 - gamma*log(rr / rref(i)).^2;
                [vm, im] = max(v);
                if vm > best(i)
                    best(i) = vm;  prev(i) = j(im);
                end
            end
        end

        jo = lo - 1;                              % candidates older than 3 RR
        if jo >= 1
            v = pm(jo) - pen3 + zc(i) - z0;
            if v > best(i)
                best(i) = v;  prev(i) = pa(jo);
            end
        end

        if i == 1 || best(i) > pm(i-1)
            pm(i) = best(i);    pa(i) = i;
        else
            pm(i) = pm(i-1);    pa(i) = pa(i-1);
        end
    end

    [~, i] = max(best);
    sel = zeros(0, 1);
    while i > 0
        sel(end+1, 1) = i;                        %#ok<AGROW>
        i = prev(i);
    end
    sel = flipud(sel);
end
