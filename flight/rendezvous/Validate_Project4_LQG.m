function report = Validate_Project4_LQG(checkSimulink)
% Run after extracting: Validate_Project4_LQG(true) checks model-loop agreement.
if nargin<1, checkSimulink = true; end
cfg = Project4_LQG_Config(struct('tf',100));
noise = Project4_Noise(cfg);
again = Project4_Noise(cfg);
assert(isequal(noise.process,again.process) && ...
    isequal(noise.measurement,again.measurement),'Noise is not reproducible.');
assert(all(abs(std(noise.process,0,1)./cfg.processStd.'-1)<0.15));
assert(all(abs(std(noise.measurement,0,1)./cfg.measurementStd.'-1)<0.15));
priorResidual = cfg.Ad*cfg.Pprior*cfg.Ad' ...
    -cfg.Ad*cfg.Pprior*cfg.C'/(cfg.C*cfg.Pprior*cfg.C'+cfg.Vsample) ...
    *cfg.C*cfg.Pprior*cfg.Ad'+cfg.Qd-cfg.Pprior;
assert(norm(priorResidual,'fro')/max(1,norm(cfg.Pprior,'fro'))<1e-8);
logs = Run_LQG_MATLAB(cfg,noise);
metrics = Project4_Metrics(logs,cfg);
assert(norm(logs.state(1,:).'-cfg.s0)<1e-12);
assert(max(abs((logs.measurement-logs.output)-noise.measurement),[],'all')<1e-10);
expected = (cfg.Ad*logs.state(1:end-1,:).' + ...
    cfg.Bd*logs.acceleration(1:end-1,:).' + cfg.Gd*noise.process(1:end-1,:).').';
assert(max(abs(expected-logs.state(2:end,:)),[],'all')<1e-9);
assert(any(vecnorm(logs.commandedForce,2,2)>cfg.forceLimit) && metrics.forceLimitMet);
holdCfg = Project4_LQG_Config(struct('tf',10,'s0',cfg.target,'noiseEnabled',false));
held = Run_LQG_MATLAB(holdCfg);
assert(max(abs(held.state-holdCfg.target.'),[],'all')<1e-8);
nominalCfg = Project4_LQG_Config(struct('noiseEnabled',false));
nominal = Run_LQG_MATLAB(nominalCfg);
report.nominal = Project4_Metrics(nominal,nominalCfg);
assert(all(report.nominal.overshootPercent<=5));
assert(all(report.nominal.meanWithinTolerance));
report.shortNoisy = metrics;
fullNoisyCfg = Project4_LQG_Config;
fullNoisy = Run_LQG_MATLAB(fullNoisyCfg);
report.fullNoisy = Project4_Metrics(fullNoisy,fullNoisyCfg);
% Stochastic excursions are measured, never silently replaced by a nominal pass.
report.noisyOvershootWithinFivePercent = all(report.fullNoisy.overshootPercent<=5);
report.simulinkCompared = false;
if checkSimulink
    simulated = Run_LQG_Simulink(cfg,noise);
    report.stateAgreement = max(abs(simulated.state-logs.state),[],'all');
    report.estimateAgreement = max(abs(simulated.estimate-logs.estimate),[],'all');
    report.forceAgreement = max(abs(simulated.force-logs.force),[],'all');
    assert(report.stateAgreement<1e-7 && report.estimateAgreement<1e-7 ...
        && report.forceAgreement<1e-8,'Simulink and reference loop disagree.');
    report.simulinkCompared = true;
end
fprintf('PASS: sampling, Gaussian draws, KF covariance, equilibrium, vector limit, nominal tracking.\n');
if report.simulinkCompared, fprintf('PASS: Simulink and MATLAB loop agree.\n'); end
disp(report.nominal);
disp(report.fullNoisy);
if ~report.noisyOvershootWithinFivePercent
    fprintf('NOTE: this noisy realization exceeds 5%% overshoot; see fullNoisy metrics.\n');
end
end
