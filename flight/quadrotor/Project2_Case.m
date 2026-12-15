function C = Project2_Case(case_name, P)
%PROJECT2_CASE Initial conditions and rotor inputs for one trimmed motion.
% C = Project2_Case('hover' | 'spin' | 'sluf', P)
% State ordering: [north east down u v w phi theta psi p q r]'.

if nargin < 1 || isempty(case_name)
    case_name = 'hover';
end
if nargin < 2
    P = Project2_Parameters();
end
case_name = lower(strtrim(char(case_name)));

C.name = case_name;
C.position0 = [0; 0; -P.altitude]; % NED: height +10 m means down -10 m
C.angles0 = zeros(3,1);           % [roll; pitch; yaw] [rad]
C.velocityBody0 = zeros(3,1);     % [u; v; w] [m/s]
C.bodyRates0 = zeros(3,1);        % [p; q; r] [rad/s]

% T = k1*sum(delta) = mt*g. Parentheses also make this work when k1 ~= 1.
C.delta = (P.mt*P.g/(4*P.k1))*ones(4,1);
C.rotorSpeedRadps = sqrt(C.delta); % delta is squared rotor speed

switch case_name
    case 'hover'
        C.title = 'Altitude hold';
    case 'spin'
        C.title = 'Altitude hold plus steady yaw';
        C.bodyRates0(3) = P.yawRate;
        % Without yaw damping, an existing constant spin needs zero NET
        % yaw torque. Nonzero torque would accelerate the spin.
    case 'sluf'
        C.title = 'Straight level unaccelerated flight';
        C.velocityBody0(1) = P.forwardSpeed;
        % With no airframe drag, level thrust balances weight and an
        % existing horizontal velocity persists. Tilting would accelerate
        % the vehicle unless another horizontal force balanced the thrust.
    otherwise
        error('Project2:UnknownCase', ...
            'Choose flight case ''hover'', ''spin'', or ''sluf''.');
end

C.velocityEarth0 = Trans_Kinematic([C.velocityBody0; C.angles0]);
C.state0 = [C.position0; C.velocityBody0; C.angles0; C.bodyRates0];
% Trim does not require position or yaw to stop changing.
C.desiredDerivative = [C.velocityEarth0; zeros(3,1); ...
                      0; 0; C.bodyRates0(3); zeros(3,1)];
end
