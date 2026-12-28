function [denoisedECG, noisyBeatImage, denoisedBeatImage, info] = periodicNLM_ECG_PanTompkins( ...
                                  noisyECG, samplingFrequency, ...
                                  searchWindowSize, comparisonWindowSize, ...
                                  degreeOfSmoothing, numResidualPasses, opts)
% PERIODICNLM_ECG_PANTOMPKINS
% Periodic non-local-means (imnlmfilt) ECG denoising on RR-warped beat images.
%
%   1. R-peaks: Pan-Tompkins, then matched filtering of the whole ECG with the
%      median QRS (refineRpeaksMF), then template re-alignment.
%   2. Row k of the image holds all samples from r(k-1)+1 to r(k+1)-1, that is,
%      from just after the previous R-peak to just before the next one.
%   3. Every row is interpolated to the same length. The sample position of
%      each column is stored (info.pos), with the stretch factors (info.factor).
%   4. The image is filtered with NLM.
%   5. Every filtered row is interpolated back to its original samples and the
%      rows are combined by weighted overlap-add.
%
% Inputs
%   noisyECG, samplingFrequency : noisy ECG and sampling frequency (Hz)
%   searchWindowSize     : NLM search window, odd              (default 21)
%   comparisonWindowSize : NLM comparison window, odd          (default 5)
%   degreeOfSmoothing    : DegreeOfSmoothing, image in [0,1]   ([] = automatic)
%   numResidualPasses    : residual add-back passes            (default 1)
%   opts                 : struct with optional fields
%       .baseline  'median' (default) | 'none'
%       .refine    true (default) | false   matched-filter refinement
%       .mfArgs    name-value cell passed to refineRpeaksMF
%       .warp      'twosided' (default): previous-to-current and current-to-next
%                  intervals are stretched separately, so the current R-peak is
%                  in the same column of every row
%                  'single': one stretch factor for the whole segment
%       .window    'triangular' (default) | 'uniform'  overlap-add weights
%
% Outputs
%   denoisedECG : denoised ECG, same size as noisyECG
%   noisyBeatImage, denoisedBeatImage : beat image before and after NLM
%   info   : rpeaks, pos (numBeats x rowLength sample position of each column),
%            factor (columns per sample, numBeats x 2: before and after the
%            R-peak), segStart, segEnd, halfLen, and the detector outputs
%
% Requires: panTompkins.m, refineRpeaksMF.m, Image Processing Toolbox,
%           Signal Processing Toolbox.

    if nargin < 3 || isempty(searchWindowSize),     searchWindowSize     = 21; end
    if nargin < 4 || isempty(comparisonWindowSize), comparisonWindowSize = 5;  end
    if nargin < 5,                                  degreeOfSmoothing    = []; end
    if nargin < 6 || isempty(numResidualPasses),    numResidualPasses    = 1;  end
    if nargin < 7 || isempty(opts),                 opts                 = struct(); end

    baselineMethod         = getOpt(opts, 'baseline', 'median');
    useMatchedFilter       = getOpt(opts, 'refine',   true);
    matchedFilterArguments = getOpt(opts, 'mfArgs',   {});
    warpMode               = lower(getOpt(opts, 'warp',   'twosided'));
    windowType             = lower(getOpt(opts, 'window', 'triangular'));
    assert(any(strcmp(warpMode,   {'twosided','single'})),    'Unknown opts.warp');
    assert(any(strcmp(windowType, {'triangular','uniform'})), 'Unknown opts.window');

    searchWindowSize     = makeOdd(searchWindowSize);
    comparisonWindowSize = makeOdd(comparisonWindowSize);

    originalSize = size(noisyECG);
    noisyECG     = double(noisyECG(:));
    numSamples   = numel(noisyECG);
    centeredECG  = noisyECG - median(noisyECG);

    %% 0. baseline wander
    switch lower(baselineMethod)
        case 'median'
            estimatedBaseline = movmedian(movmedian(centeredECG, ...
                makeOdd(0.2*samplingFrequency)), makeOdd(0.6*samplingFrequency));
        case 'none'
            estimatedBaseline = zeros(numSamples, 1);
        otherwise
            error('opts.baseline must be ''median'' or ''none''.');
    end
    baselineRemovedECG = centeredECG - estimatedBaseline;   % not band-passed

    %% 1. R-peaks: Pan-Tompkins + matched filter on the entire ECG
    [panTompkinsLocations, panTompkinsInfo] = panTompkins(baselineRemovedECG, samplingFrequency);
    panTompkinsLocations = panTompkinsLocations(:);
    if useMatchedFilter
        [rPeakLocations, matchedFilterInfo] = refineRpeaksMF(baselineRemovedECG, ...
            samplingFrequency, panTompkinsLocations, matchedFilterArguments{:});
    else
        rPeakLocations = panTompkinsLocations;  matchedFilterInfo = [];
    end
    rPeakLocations         = rPeakLocations(:);
    matchedFilterLocations = rPeakLocations;

    %% 2. re-align the R-peaks to the median beat
    templateHalfWidth = round(0.10*samplingFrequency);
    maxShift          = round(0.05*samplingFrequency);
    for iteration = 1:3
        usableIndices = find(rPeakLocations-templateHalfWidth-maxShift >= 1 & ...
                             rPeakLocations+templateHalfWidth+maxShift <= numSamples);
        beatSegments = zeros(numel(usableIndices), 2*templateHalfWidth+1);
        for beatIndex = 1:numel(usableIndices)
            beatSegments(beatIndex,:) = baselineRemovedECG( ...
                rPeakLocations(usableIndices(beatIndex))-templateHalfWidth : ...
                rPeakLocations(usableIndices(beatIndex))+templateHalfWidth).';
        end
        beatTemplate = median(beatSegments, 1).';
        beatTemplate = beatTemplate - mean(beatTemplate);
        for beatIndex = 1:numel(usableIndices)
            peakSample        = rPeakLocations(usableIndices(beatIndex));
            correlationScores = zeros(2*maxShift+1, 1);
            for shift = -maxShift:maxShift
                correlationScores(shift+maxShift+1) = baselineRemovedECG( ...
                    peakSample+shift-templateHalfWidth : ...
                    peakSample+shift+templateHalfWidth).' * beatTemplate;
            end
            [~, bestIndex] = max(correlationScores);
            rPeakLocations(usableIndices(beatIndex)) = peakSample + bestIndex - 1 - maxShift;
        end
        rPeakLocations = unique(rPeakLocations);
    end
    numBeats = numel(rPeakLocations);
    if numBeats < 10
        error('Only %d beats found; need at least 10.', numBeats);
    end

    %% 3. previous R to next R segments, interpolated to a common length
    rrIntervals = diff(rPeakLocations);
    % virtual peaks so that the first and last beats also get a row
    extendedPeaks = [rPeakLocations(1)-rrIntervals(1); rPeakLocations; ...
                     rPeakLocations(end)+rrIntervals(end)];

    % columns per half: long enough that nearly all intervals are up-sampled
    halfLength = min(max(rrIntervals), round(1.5*median(rrIntervals))) + 1;
    rowLength  = 2*halfLength - 1;

    beatImage = zeros(numBeats, rowLength);  samplePositions = zeros(numBeats, rowLength);
    stretchFactors = zeros(numBeats, 2);
    segmentStarts  = zeros(numBeats, 1);     segmentEnds = zeros(numBeats, 1);
    for beatIndex = 1:numBeats
        previousPeak = extendedPeaks(beatIndex);
        currentPeak  = extendedPeaks(beatIndex+1);
        nextPeak     = extendedPeaks(beatIndex+2);
        segmentStart = previousPeak + 1;        % one sample after the previous R
        segmentEnd   = nextPeak - 1;            % one sample before the next R

        if strcmp(warpMode, 'twosided')
            leftPositions  = linspace(segmentStart, currentPeak, halfLength);
            rightPositions = linspace(currentPeak, segmentEnd, halfLength);
            samplePositions(beatIndex,:) = [leftPositions, rightPositions(2:end)];
            stretchFactors(beatIndex,:)  = [(halfLength-1)/(currentPeak-segmentStart), ...
                                            (halfLength-1)/(segmentEnd-currentPeak)];
        else
            samplePositions(beatIndex,:) = linspace(segmentStart, segmentEnd, rowLength);
            stretchFactors(beatIndex,:)  = (rowLength-1)/(segmentEnd-segmentStart);
        end

        % samples outside the record repeat the first / last value
        queryPositions = min(max(samplePositions(beatIndex,:), 1), numSamples);
        beatImage(beatIndex,:) = interp1((1:numSamples).', baselineRemovedECG, ...
                                         queryPositions, 'spline');
        segmentStarts(beatIndex) = segmentStart;  segmentEnds(beatIndex) = segmentEnd;
    end

    %% 4. NLM on the beat image
    minimumValue = min(beatImage(:));  maximumValue = max(beatImage(:));
    valueRange = maximumValue - minimumValue;
    if valueRange == 0, valueRange = 1; end
    normalizedImage = (beatImage - minimumValue) / valueRange;

    nlmArguments = {'SearchWindowSize', searchWindowSize, ...
                    'ComparisonWindowSize', comparisonWindowSize};
    if ~isempty(degreeOfSmoothing)
        nlmArguments = [{'DegreeOfSmoothing', degreeOfSmoothing}, nlmArguments];
    end
    filteredImage = imnlmfilt(normalizedImage, nlmArguments{:});
    %% Try DnCNN - Convert image to single precision
    % singleImage = im2single(normalizedImage);
    % % Load pretrained DnCNN
    % dncnnNetwork = denoisingNetwork('DnCNN');
    % % Apply denoising
    % filteredImage = denoiseImage(singleImage, dncnnNetwork);

    for passIndex = 1:numResidualPasses     % add back structure NLM removed
        residualImage    = normalizedImage - filteredImage;
        filteredResidual = imnlmfilt(min(max(residualImage + 0.5, 0), 1), nlmArguments{:}) - 0.5;
        % filteredResidual = denoiseImage(min(max(residualImage + 0.5, 0), 1), dncnnNetwork) - 0.5;
        filteredImage    = filteredImage + filteredResidual;
    end
    denoisedBeatImage = filteredImage*valueRange + minimumValue;

    %% 5. undo the interpolation and overlap-add
    weightedSum = zeros(numSamples, 1);  totalWeight = zeros(numSamples, 1);
    for beatIndex = 1:numBeats
        sampleIndices = (max(segmentStarts(beatIndex),1) : ...
                         min(segmentEnds(beatIndex),numSamples)).';
        beatValues = interp1(samplePositions(beatIndex,:).', ...
                             denoisedBeatImage(beatIndex,:).', sampleIndices, 'spline');

        sampleWeights = ones(size(sampleIndices));
        if strcmp(windowType, 'triangular')      % 1 at own R-peak, ~0 at the ends
            previousPeak = extendedPeaks(beatIndex);
            currentPeak  = extendedPeaks(beatIndex+1);
            nextPeak     = extendedPeaks(beatIndex+2);
            isBeforePeak = sampleIndices <= currentPeak;
            sampleWeights(isBeforePeak)  = (sampleIndices(isBeforePeak) - previousPeak) / ...
                                           (currentPeak - previousPeak);
            sampleWeights(~isBeforePeak) = (nextPeak - sampleIndices(~isBeforePeak)) / ...
                                           (nextPeak - currentPeak);
        end
        weightedSum(sampleIndices) = weightedSum(sampleIndices) + sampleWeights.*beatValues;
        totalWeight(sampleIndices) = totalWeight(sampleIndices) + sampleWeights;
    end
    isCovered = totalWeight > 0;
    denoisedECG = baselineRemovedECG;       % anything uncovered stays unfiltered
    denoisedECG(isCovered) = weightedSum(isCovered) ./ totalWeight(isCovered);
    denoisedECG = reshape(denoisedECG + median(noisyECG), originalSize);

    noisyBeatImage    = beatImage + median(noisyECG);
    denoisedBeatImage = denoisedBeatImage + median(noisyECG);

    info = struct('rpeaks', rPeakLocations, 'rpeaksPT', panTompkinsLocations, ...
                  'rpeaksMF', matchedFilterLocations, ...
                  'pt', panTompkinsInfo, 'mf', matchedFilterInfo, ...
                  'baseline', estimatedBaseline, ...
                  'pos', samplePositions, 'factor', stretchFactors, ...
                  'segStart', segmentStarts, 'segEnd', segmentEnds, ...
                  'halfLen', halfLength, ...
                  'covered', isCovered, 'DoS', degreeOfSmoothing, ...
                  'searchSize', searchWindowSize, 'compareSize', comparisonWindowSize);
end

function oddNumber = makeOdd(inputNumber)
    oddNumber = max(3, round(inputNumber));
    if mod(oddNumber, 2) == 0, oddNumber = oddNumber + 1; end
end

function optionValue = getOpt(options, optionName, defaultValue)
    if isfield(options, optionName) && ~isempty(options.(optionName))
        optionValue = options.(optionName);
    else
        optionValue = defaultValue;
    end
end
