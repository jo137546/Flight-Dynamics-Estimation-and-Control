function summary = Check_Project2()
%CHECK_PROJECT2 Check the quadrotor helpers using geometry and conservation.
% Run Check_Project2 from this folder before running the main script.
% Uses base MATLAB only; it does not open Simulink or write any files.
% An assertion stops execution and names the failed physical check.
% With an output, returns check names and residuals; otherwise prints success.

checkNames = {};
residuals = [];
tolerance = 1e-10;

mass = 0.29;
g = 9.8;
k1 = 1;
k2 = 0.02;
arm = 0.2;
J = MomentsofInertia([0.25; 0.03; 0.01; arm]);
deltaHover = (mass*g/(4*k1))*ones(4,1);

% 1. Equal thrust balances weight and produces no moments.
hoverFT = FT_Quad([0; 0; deltaHover; k1; k2; arm; mass; g]);
recordCheck('Equal-thrust hover force and moment balance', hoverFT, zeros(6,1));

% 2. Obtain each rotor's moments directly from its physical position.
% r x F determines roll and pitch; rotor spin sense determines yaw.
% Nonunit coefficients also check that coefficient scaling is retained.
k1Rotor = 1.7;
k2Rotor = 0.31;
armRotor = 0.23;
rotorPositions = [armRotor, 0, -armRotor, 0;
                  0, armRotor, 0, -armRotor;
                  0, 0, 0, 0];
yawSigns = [-1, 1, -1, 1];
rotorNames = {'front', 'right', 'back', 'left'};
command = 0.43;
for rotor = 1:4
    delta = zeros(4,1);
    delta(rotor) = command;
    actualFT = FT_Quad([0; 0; delta; k1Rotor; k2Rotor; armRotor; mass; g]);
    rotorForce = [0; 0; -k1Rotor*command];
    expectedMoment = cross(rotorPositions(:,rotor), rotorForce) ...
                     + [0; 0; yawSigns(rotor)*k2Rotor*command];
    expectedFT = [[0; 0; g] + rotorForce/mass; expectedMoment];
    recordCheck(['Rotor geometry: ' rotorNames{rotor}], actualFT, expectedFT);
end

% 3. A coordinate rotation preserves lengths, orientation, and handedness.
% Build its columns by transforming unit vectors through the actual helper.
angles = [0.37; -0.42; 1.1];
C = bodyToNED(angles);
recordCheck('General-angle rotation orthogonality', C.'*C, eye(3));
recordCheck('General-angle rotation determinant', det(C), 1);
recordCheck('Positive 90-degree yaw maps forward to east', ...
    Trans_Kinematic([1; 0; 0; 0; 0; pi/2]), [0; 1; 0]);
recordCheck('Level body-down velocity maps to NED down', ...
    Trans_Kinematic([0; 0; 1; 0; 0; 0]), [0; 0; 1]);

% For a 3-2-1 sequence, add the three angular-velocity vectors about their
% actual axes: yaw about NED down, pitch about the yawed lateral axis,
% and roll about the final body-forward axis. This checks the Euler map.
testRates = [0.3; -0.4; 0.2];
eulerRates = Rotational_Kinematic([testRates; angles(1:2)]);
assert(isequal(size(eulerRates), [3, 1]), ...
    'Euler-rate transformation must return three angle derivatives.');
pitchAxisNED = [-sin(angles(3)); cos(angles(3)); 0];
angularVelocityFromEuler = eulerRates(1)*C(:,1) ...
    + eulerRates(2)*pitchAxisNED + eulerRates(3)*[0; 0; 1];
recordCheck('Euler-rate consistency with physical rotation axes', ...
    angularVelocityFromEuler, C*testRates);

% 4. Constant horizontal inertial velocity during pure yaw needs a changing
% body velocity. Independently use the vector transport identity:
% d(V_N)/dt = C*d(V_B)/dt + Omega_N x V_N.
yawAngles = [0; 0; 0.7];
Cyaw = bodyToNED(yawAngles);
velocityNED = [3; -1.5; 0];
velocityBody = Cyaw.'*velocityNED;
ratesBody = [0; 0; 0.6];
bodyDerivative = dynamics([velocityBody; ratesBody; zeros(6,1); J]);
velocityDerivativeNED = Cyaw*bodyDerivative(1:3) ...
    + cross(Cyaw*ratesBody, velocityNED);
recordCheck('Horizontal velocity transport during yaw', ...
    velocityDerivativeNED, zeros(3,1));

% 5. With no external torque, rotational kinetic energy and the angular
% momentum vector in inertial axes must be constant. Use unequal principal
% inertias and nonzero rates so that the gyroscopic terms cannot vanish.
Jtest = [0.020; 0.031; 0.047];
omega = [0.8; -0.6; 1.1];
torqueFreeDerivative = dynamics([zeros(3,1); omega; zeros(6,1); Jtest]);
omegaDot = torqueFreeDerivative(4:6);
energyDerivative = dot(omega, Jtest.*omegaDot);
momentumBody = Jtest.*omega;
momentumDerivativeNED = C*(Jtest.*omegaDot) ...
    + cross(C*omega, C*momentumBody);
recordCheck('Torque-free rotational energy conservation', energyDerivative, 0);
recordCheck('Torque-free inertial angular momentum conservation', ...
    momentumDerivativeNED, zeros(3,1));

% 6. Expected derivatives for the three project flight conditions.
% All may start at [0;0;-10] m NED: position itself does not enter these
% free-space equations. Steady spin starts with yaw rate and zero yaw torque.
caseNames = {'Hover derivatives', 'Steady-spin derivatives', 'SLUF derivatives'};
caseVelocities = [0, 0, 5; 0, 0, 0; 0, 0, 0];
caseRates = [0, 0, 0; 0, 0, 0; 0, 0.5, 0];
expected = zeros(12,3);
expected(9,2) = 0.5; % Spin: yaw angle increases at 0.5 rad/s.
expected(1,3) = 5;   % SLUF: north position increases at 5 m/s.
for flightCase = 1:3
    vBody = caseVelocities(:,flightCase);
    rates = caseRates(:,flightCase);
    attitude = zeros(3,1);
    FT = FT_Quad([attitude(1:2); deltaHover; k1; k2; arm; mass; g]);
    velocityAndRateDerivative = dynamics([vBody; rates; FT; J]);
    derivative = [Trans_Kinematic([vBody; attitude]);
                  velocityAndRateDerivative(1:3);
                  Rotational_Kinematic([rates; attitude(1:2)]);
                  velocityAndRateDerivative(4:6)];
    % Ordering: NED position, body velocity, Euler angles, body angular rate.
    recordCheck(caseNames{flightCase}, derivative, expected(:,flightCase));
end

% 7. Older block/function names must preserve the canonical helper results.
delta = [0.4; 0.7; 0.5; 0.9];
recordCheck('Legacy force interface', ...
    Forces_torques([delta; angles(1:2); k1; k2; arm; mass]), ...
    FT_Quad([angles(1:2); delta; k1; k2; arm; mass; g]));
recordCheck('Legacy rotational-kinematics alias', ...
    Rotational_kine([omega; angles(1:2)]), ...
    Rotational_Kinematic([omega; angles(1:2)]));
recordCheck('Legacy translational-kinematics alias', ...
    Trans_kine([2; -0.7; 0.3; angles]), ...
    Trans_Kinematic([2; -0.7; 0.3; angles]));

summary.passed = true;
summary.count = numel(checkNames);
summary.checks = checkNames;
summary.residuals = residuals;
summary.maxResidual = max(residuals);
summary.tolerance = tolerance;
if nargout == 0
    fprintf('Check_Project2: %d checks passed (largest residual %.3g).\n', ...
        summary.count, summary.maxResidual);
end

    function recordCheck(name, actual, target)
        % Report absolute residuals, with a tolerance scaled by target size.
        assert(isequal(size(actual), size(target)), ...
            [name ': output dimensions do not match.']);
        assert(all(isfinite(actual(:))), [name ': output is not finite.']);
        residual = max(abs(actual(:) - target(:)));
        scale = max(1, max(abs(target(:))));
        assert(residual <= tolerance*scale, ...
            sprintf('%s failed: residual %.3g exceeds %.3g.', ...
                name, residual, tolerance*scale));
        checkNames{end+1,1} = name;
        residuals(end+1,1) = residual;
    end
end

function C = bodyToNED(angles)
% Extract the actual helper's linear transformation without duplicating it.
basis = eye(3);
C = zeros(3);
for axisIndex = 1:3
    C(:,axisIndex) = Trans_Kinematic([basis(:,axisIndex); angles]);
end
end
