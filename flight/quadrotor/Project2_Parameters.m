function P = Project2_Parameters()
%PROJECT2_PARAMETERS Illustrative parameters for the three trim simulations.
% These are teaching-model values, not identified parameters of real hardware.

P.M = 0.25;           % Central spherical body mass [kg]
P.mRotor = 0.01;      % Point mass at each of four rotor locations [kg]
P.mt = P.M + 4*P.mRotor; % Total mass [kg]
P.l = 0.20;           % Centre-to-rotor distance [m]
P.R = 0.03;           % Central sphere radius [m]
P.J = MomentsofInertia([P.M; P.R; P.mRotor; P.l]); % [kg*m^2]
P.g = 9.8;            % Gravity [m/s^2], retained from the starter

% delta_i = Omega_i^2, with Omega_i in rad/s.
% F_i = k1*delta_i and reaction-torque magnitude = k2*delta_i.
P.k1 = 4.0e-6;        % Thrust coefficient [N / (rad/s)^2]
P.k2 = 8.0e-8;        % Reaction-torque coefficient [N*m / (rad/s)^2]
% These illustrative coefficients give a hover speed of about 421.5 rad/s
% (4025 rpm). They are selected model values, not measured motor data.

P.altitude = 10;      % Height above the local reference plane [m]
P.forwardSpeed = 5;   % Northward speed for SLUF [m/s]
P.yawRate = 20*pi/180; % Constant positive yaw rate for spin [rad/s]
P.tf = 15;            % Simulation duration [s]
P.dt = 0.02;          % MATLAB output interval / Simulink maximum step [s]
P.RelTol = 1e-8;
P.AbsTol = 1e-10;

% Model assumptions: rigid body, diagonal inertia, no wind, no airframe
% drag or body-rate damping, instantaneous rotor commands, constant mass.
% Propeller reaction torque IS retained through k2*delta.
% These runs start AT trim. They do not model a takeoff or a feedback loop.
end
