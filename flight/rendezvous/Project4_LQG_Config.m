function cfg = Project4_LQG_Config(overrides)
% Design a sampled LQG tracker for the same circular CW plant.
% Noise convention: independent Gaussian DERIVATIVE samples held for Ts.
% The squared quantities are treated as variances, not PSDs.
% Requires Control System Toolbox for dlqr; no statistics toolbox required.
if nargin < 1, overrides = struct; end
cfg.Ts = 0.1;
cfg.tf = ceil(2*pi/sqrt(3.986e14/(6898e3)^3));
cfg.mass = 10;
cfg.forceLimit = 0.2;                 % Total thrust-vector norm, N.
cfg.s0 = [100;200;20;0.9;-1;0.5];
cfg.target = [50;50;0;0;0;0];
cfg.processStd = [1;1;1;0.01;0.01;0.01]; % m/s then m/s^2, per sample.
cfg.measurementStd = 0.5*ones(3,1);   % Position sensor, m, per sample.
cfg.processSeed = 1911;
cfg.measurementSeed = 3911;
cfg.noiseEnabled = true;
cfg.Qstate = diag([1 1 1 3000 3000 3000]);
cfg.Raccel = 1e5*eye(3);
cfg.steadyWindow = 500;               % Last 500 s; report this choice.
cfg.positionTolerance = [2.5;2.5;2.5]; % z: assumed absolute 2.5 m, not 5% of 0.
names = fieldnames(overrides);
for j = 1:numel(names)
    assert(isfield(cfg,names{j}), 'Unknown LQG setting: %s', names{j});
    cfg.(names{j}) = overrides.(names{j});
end
validateattributes(cfg.Ts,{'double'},{'scalar','positive','finite'});
validateattributes(cfg.tf,{'double'},{'scalar','positive','finite'});
validateattributes(cfg.mass,{'double'},{'scalar','positive','finite'});
validateattributes(cfg.forceLimit,{'double'},{'scalar','positive','finite'});
validateattributes(cfg.steadyWindow,{'double'},{'scalar','positive','finite'});
validateattributes(cfg.s0,{'double'},{'vector','numel',6,'finite'});
validateattributes(cfg.target,{'double'},{'vector','numel',6,'finite'});
validateattributes(cfg.processStd,{'double'},{'vector','numel',6,'nonnegative','finite'});
validateattributes(cfg.measurementStd,{'double'},{'vector','numel',3,'positive','finite'});
validateattributes(cfg.positionTolerance,{'double'},{'vector','numel',3,'positive','finite'});
assert(abs(cfg.tf/cfg.Ts-round(cfg.tf/cfg.Ts)) < 1e-7, ...
    'tf must be an integer multiple of Ts.');
cfg.s0 = cfg.s0(:); cfg.target = cfg.target(:);
cfg.processStd = cfg.processStd(:); cfg.measurementStd = cfg.measurementStd(:);
cfg.positionTolerance = cfg.positionTolerance(:);
assert(norm(cfg.target(4:6)) == 0, 'This tracker holds a constant position reference.');
[cfg.A,cfg.B,cfg.C] = CW_Matrix;
% Augmented exponential works even though the CW A matrix is singular.
E = expm([cfg.A eye(6); zeros(6,12)]*cfg.Ts);
cfg.Ad = E(1:6,1:6);
cfg.Gd = E(1:6,7:12);
cfg.Bd = cfg.Gd*cfg.B;
cfg.Wsample = diag(cfg.processStd.^2);
cfg.Vsample = diag(cfg.measurementStd.^2);
cfg.Qd = cfg.Gd*cfg.Wsample*cfg.Gd';
cfg.Qd = (cfg.Qd+cfg.Qd')/2;
[cfg.K,cfg.Pcontrol,cfg.controlPoles] = ...
    dlqr(cfg.Ad,cfg.Bd,cfg.Qstate,cfg.Raccel);
% Dual DARE returns PRIOR covariance. M is the current-measurement gain.
[~,cfg.Pprior] = dlqr(cfg.Ad',cfg.C',cfg.Qd,cfg.Vsample);
cfg.Pprior = (cfg.Pprior+cfg.Pprior')/2;
cfg.M = (cfg.Pprior*cfg.C')/(cfg.C*cfg.Pprior*cfg.C'+cfg.Vsample);
cfg.Aest = cfg.Ad*(eye(6)-cfg.M*cfg.C);
cfg.Best = [cfg.Bd cfg.Ad*cfg.M];      % Input order: [applied u; measured y].
cfg.estimatorPoles = eig(cfg.Aest);
cfg.uEquilibrium = -(cfg.A*cfg.target);
cfg.uEquilibrium = cfg.uEquilibrium(4:6);
cfg.maxAcceleration = cfg.forceLimit/cfg.mass;
assert(norm(cfg.A*cfg.target+cfg.B*cfg.uEquilibrium) < 1e-10);
assert(norm(cfg.Ad*cfg.target+cfg.Bd*cfg.uEquilibrium-cfg.target) < 1e-8);
assert(cfg.mass*norm(cfg.uEquilibrium) < cfg.forceLimit, 'Target holding force exceeds limit.');
assert(all(abs(cfg.controlPoles)<1) && all(abs(cfg.estimatorPoles)<1), 'Unstable linear design.');
assert(min(eig(cfg.Pprior)) > -1e-9 && min(eig(cfg.Qd)) > -1e-12);
end
