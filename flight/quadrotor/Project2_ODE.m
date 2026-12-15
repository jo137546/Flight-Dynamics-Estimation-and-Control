function dx = Project2_ODE(~, x, P, C)
%PROJECT2_ODE Same 12-state equations as the supplied Simulink block chain.
% Provides a base-MATLAB ode45 route and a way to inspect the derivatives.
% State: [north east down u v w phi theta psi p q r]'.

velocityBody = x(4:6);
angles = x(7:9);
bodyRates = x(10:12);

FT = FT_Quad([angles(1:2); C.delta; P.k1; P.k2; P.l; P.mt; P.g]);
velocityRate = dynamics([velocityBody; bodyRates; FT; P.J]);
positionRate = Trans_Kinematic([velocityBody; angles]);
angleRate = Rotational_Kinematic([bodyRates; angles(1:2)]);

dx = [positionRate; velocityRate(1:3); angleRate; velocityRate(4:6)];
end
