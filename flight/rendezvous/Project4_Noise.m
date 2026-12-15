function noise = Project4_Noise(cfg)
% Pre-generate each Gaussian draw ONCE, outside solver/function evaluations.
% Separate local streams leave the user's global random generator unchanged.
noise.time = (0:round(cfg.tf/cfg.Ts))'*cfg.Ts;
N = numel(noise.time);
if cfg.noiseEnabled
    processStream = RandStream('mt19937ar','Seed',cfg.processSeed);
    sensorStream = RandStream('mt19937ar','Seed',cfg.measurementSeed);
    noise.process = randn(processStream,N,6).*cfg.processStd.';
    noise.measurement = randn(sensorStream,N,3).*cfg.measurementStd.';
else
    noise.process = zeros(N,6);
    noise.measurement = zeros(N,3);
end
% From Workspace blocks use zero-order hold (Interpolate = off).
noise.processInput = [noise.time noise.process];
noise.measurementInput = [noise.time noise.measurement];
end
