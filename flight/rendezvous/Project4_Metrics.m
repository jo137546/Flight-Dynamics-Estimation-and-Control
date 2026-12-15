function metrics = Project4_Metrics(logs,cfg)
% Measure full simulation logs; never use the decimated rendering data.
t = logs.time(:);
error = logs.state(:,1:3)-cfg.target(1:3).';
window = t >= max(t(1),t(end)-cfg.steadyWindow);
metrics.windowStart = t(find(window,1));
metrics.windowEnd = t(end);
metrics.meanErrorM = mean(error(window,:),1);
metrics.rmsErrorM = sqrt(mean(error(window,:).^2,1));
metrics.stdErrorM = std(error(window,:),0,1);
metrics.maxAbsWindowErrorM = max(abs(error(window,:)),[],1);
metrics.fractionInsideBand = mean(abs(error(window,:))<=cfg.positionTolerance.',1);
metrics.steadyMeanPercent = nan(1,3);
nonzero = cfg.target(1:3)~=0;
metrics.steadyMeanPercent(nonzero) = ...
    100*abs(metrics.meanErrorM(nonzero))./abs(cfg.target(find(nonzero)).');
metrics.meanWithinTolerance = abs(metrics.meanErrorM)<=cfg.positionTolerance.';
delta = cfg.target(1:3)-cfg.s0(1:3);
metrics.overshootPercent = nan(1,3);
metrics.lastEntryTimeS = nan(1,3);
for j = 1:3
    if delta(j)~=0
        metrics.overshootPercent(j) = 100*max(max(0, ...
            sign(delta(j))*error(:,j)))/abs(delta(j));
    end
    lastOutside = find(abs(error(:,j))>cfg.positionTolerance(j),1,'last');
    if isempty(lastOutside)
        metrics.lastEntryTimeS(j) = t(1);
    elseif lastOutside < numel(t)
        metrics.lastEntryTimeS(j) = t(lastOutside+1);
    end
end
normForce = vecnorm(logs.force,2,2);
normCommand = vecnorm(logs.commandedForce,2,2);
metrics.peakAppliedForceN = max(normForce);
metrics.peakCommandedForceN = max(normCommand);
metrics.forceLimitMet = metrics.peakAppliedForceN<=cfg.forceLimit+1e-10;
metrics.saturatedTimeS = sum(diff(t).*(normCommand(1:end-1)>cfg.forceLimit+1e-10));
metrics.estimationRMSE = sqrt(mean((logs.estimate-logs.state).^2,1));
metrics.measurementRMSE = sqrt(mean((logs.measurement-logs.output).^2,1));
metrics.processSampleMean = mean(logs.processNoise(1:end-1,:),1);
metrics.processSampleStd = std(logs.processNoise(1:end-1,:),0,1);
metrics.measurementSampleStd = std(logs.measurementNoise,0,1);
metrics.noiseEnabled = cfg.noiseEnabled;
metrics.engine = logs.engine;
assert(all(isfinite(logs.state(:))) && all(isfinite(logs.estimate(:))), 'Nonfinite states.');
assert(metrics.forceLimitMet,'Applied force violates the vector limit.');
end
