function logs = Run_LQG_MATLAB(cfg,noise)
% Exact sampled-state reference implementation; also runs without Simulink.
% Uses the SAME plant, Kalman design, noise arrays and limiter as the model.
if nargin < 2, noise = Project4_Noise(cfg); end
N = numel(noise.time);
logs.time = noise.time;
logs.state = zeros(N,6); logs.estimate = zeros(N,6);
logs.measurement = zeros(N,3);
logs.acceleration = zeros(N,3); logs.command = zeros(N,3);
s = cfg.s0;
prior = cfg.s0; % initial state is assumed known at initialization.
for k = 1:N
    measurement = cfg.C*s + noise.measurement(k,:).';
    estimate = prior + cfg.M*(measurement-cfg.C*prior);
    command = cfg.uEquilibrium-cfg.K*(estimate-cfg.target);
    applied = command/max(1,norm(command)/cfg.maxAcceleration);
    logs.state(k,:) = s.'; logs.estimate(k,:) = estimate.';
    logs.measurement(k,:) = measurement.';
    logs.acceleration(k,:) = applied.'; logs.command(k,:) = command.';
    if k < N
        s = cfg.Ad*s + cfg.Bd*applied + cfg.Gd*noise.process(k,:).';
        prior = cfg.Ad*estimate + cfg.Bd*applied;
    end
end
logs.output = logs.state*cfg.C';
logs.processNoise = noise.process;
logs.measurementNoise = noise.measurement;
logs.force = cfg.mass*logs.acceleration;
logs.commandedForce = cfg.mass*logs.command;
logs.engine = 'MATLAB exact discrete loop';
end
