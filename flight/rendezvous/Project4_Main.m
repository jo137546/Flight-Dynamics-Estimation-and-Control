clc; clear; close all;
% First Simulink run builds Project4_LQG.slx in this folder.
engine = 'simulink'; % 'matlab' runs identical sampled equations without Simulink.
render_orbits = true;
rho_i = [100;200;20];
drho_i = [0.9;-1;0.5];
rho_f = [50;50;0];
drho_f = [0;0;0];
yd = [rho_f;drho_f];
mf = 10;
cfg = Project4_LQG_Config(struct('s0',[rho_i;drho_i],'target',yd,'mass',mf));
tf = cfg.tf;
noise = Project4_Noise(cfg);
switch lower(engine)
    case 'simulink'
        [logs,result] = Run_LQG_Simulink(cfg,noise);
    case 'matlab'
        logs = Run_LQG_MATLAB(cfg,noise);
    otherwise
        error('engine must be simulink or matlab.');
end
% Preserve the workspace variables used by the existing renderer.
time = logs.time;
x = logs.state; y = logs.output; U = logs.force;
xhat = logs.estimate; ym = logs.measurement;
x_rho = x(:,1:3); x_drho = x(:,4:6); y_rho = y;
metrics = Project4_Metrics(logs,cfg);
resultsFolder = fullfile(fileparts(mfilename('fullpath')),'results');
if ~isfolder(resultsFolder), mkdir(resultsFolder); end
save(fullfile(resultsFolder,'Project4_LQG_Results.mat'),'cfg','logs','metrics');
axisName = {'x';'y';'z'};
summary = table(axisName,metrics.meanErrorM.',metrics.steadyMeanPercent.', ...
    metrics.rmsErrorM.',metrics.maxAbsWindowErrorM.', ...
    metrics.fractionInsideBand.',metrics.overshootPercent.', ...
    'VariableNames',{'Axis','WindowMeanError_m','MeanError_percent', ...
    'WindowRMS_m','WindowPeakAbsError_m','FractionInsideBand','RunOvershoot_percent'});
writetable(summary,fullfile(resultsFolder,'Tracking_Metrics.csv'));
disp(summary);
fprintf('Applied thrust peak %.6f N; limit %.3f N. Saturated time %.1f s.\n', ...
    metrics.peakAppliedForceN,cfg.forceLimit,metrics.saturatedTimeS);
fprintf('Statistics use %.1f to %.1f s. z tolerance is assumed absolute %.2f m.\n', ...
    metrics.windowStart,metrics.windowEnd,cfg.positionTolerance(3));
fprintf('Gaussian runs can exceed a 5%% instantaneous position band; inspect peak/RMS too.\n');
Plot_LQG_Results(logs,cfg,metrics,resultsFolder);
if render_orbits
    Render_Orbits(time,x,rho_f);
end
