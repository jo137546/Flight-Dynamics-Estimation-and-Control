% PROJECT 2: quadrotor simulation.
% Start here. Choose a case, then click Run or type Project2_Main_V2.
clear; clc; close all;

flight_case = 'hover'; % Choose 'hover', 'spin', or 'sluf'
engine = 'simulink';  % Choose 'matlab' to run the same equations with ode45

projectFolder = fileparts(mfilename('fullpath'));
cd(projectFolder); % The corrected helpers must outrank an old current folder.
addpath(projectFolder);
Check_Project2;
P = Project2_Parameters();
C = Project2_Case(flight_case,P);

% Keep the original model variable names available for the Simulink Run
% button after this script. The runner also passes these values explicitly.
k1 = P.k1; k2 = P.k2; l = P.l; mt = P.mt; g = P.g; J = P.J;
delta = C.delta;
x0 = C.position0;
a0 = C.angles0;
vel_initial = [C.velocityBody0; C.bodyRates0];
tf = P.tf;

result = Run_Quadrotor_Case(flight_case,engine,true);
simOut = result.simOut; % Named output; do not rely on the temporary ans.
