function p = Project5_Parameters()
% Project 5. Angles and angular rates in calculations use radians.
p.g = 9.80665;
p.W = 132500;                  % N
p.S = 35;                      % m^2
p.rho = 0.73612;               % kg/m^3 at 5 km geopotential altitude
p.CD0 = 0.023;
p.knRange = [0.65, 1.50];
p.kRange = [0.05, 0.12];
p.nominal = [1.0, 0.09];       % [load effectiveness, induced-drag factor]
p.x0 = [180; deg2rad([10; 20])];
p.target = [190; deg2rad([5; 10])];
p.lambda = ones(3,1);          % s_i = lambda_i*(x_i - x_des,i)
p.commandTime = 32;            % duration of smooth command transition, s
p.eta = [0.18; 0.004; 0.003]; % m/s^2, rad/s, rad/s
p.phi = [0.12; deg2rad([0.06; 0.30])];
p.bankLimit = deg2rad(60);
p.loadLimits = [-1.5, 3];
p.thrustMax = 0.4*p.W;
p.uncertainty = [0; 0.5; 0.5]; % diagonal of D
p.step = 0.01;                 % RK4 step in seconds
p.stop = 80;
end
