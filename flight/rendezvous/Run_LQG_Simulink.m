function [logs,result] = Run_LQG_Simulink(cfg,noise)
% Build/load sampled Simulink LQG model and provide parameters explicitly.
if nargin < 2, noise = Project4_Noise(cfg); end
modelFile = Build_LQG_Model;
load_system(modelFile);
in = Simulink.SimulationInput('Project4_LQG');
in = in.setVariable('cfg',cfg);
in = in.setVariable('LQG_process',noise.processInput);
in = in.setVariable('LQG_measurement',noise.measurementInput);
in = in.setModelParameter('StopTime',num2str(cfg.tf,17), ...
    'FixedStep',num2str(cfg.Ts,17),'ReturnWorkspaceOutputs','on');
result = sim(in);
logs.time = result.x.Time(:);
logs.state = reshape(result.x.Data,[],6);
logs.output = reshape(result.y.Data,[],3);
logs.estimate = reshape(result.xhat.Data,[],6);
logs.measurement = reshape(result.ym.Data,[],3);
logs.acceleration = reshape(result.U.Data,[],3);
logs.command = reshape(result.Ucmd.Data,[],3);
assert(numel(logs.time)==numel(noise.time) && ...
    max(abs(logs.time-noise.time)) < 1e-8, 'Unexpected log time grid.');
logs.processNoise = noise.process;
logs.measurementNoise = noise.measurement;
logs.force = cfg.mass*logs.acceleration;
logs.commandedForce = cfg.mass*logs.command;
logs.engine = 'Simulink exact discrete model';
end
