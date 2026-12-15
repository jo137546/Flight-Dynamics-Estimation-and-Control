function J = MomentsofInertia(U)
%MOMENTSOFINERTIA Principal inertias for a sphere plus four point-mass motors.
% U = [M R m l]: central solid-sphere mass M [kg], radius R [m],
% each motor mass m [kg], and center-to-motor arm length l [m].
% Motors lie at the front, right, back, and left in the body x-y plane.
% Arms have negligible mass. Output J = [Jx; Jy; Jz] [kg*m^2].

M = U(1);
R = U(2);
m = U(3);
l = U(4);

Jx = (2/5)*M*R^2 + 2*m*l^2;
Jy = Jx;
Jz = (2/5)*M*R^2 + 4*m*l^2;
J = [Jx; Jy; Jz];
end
