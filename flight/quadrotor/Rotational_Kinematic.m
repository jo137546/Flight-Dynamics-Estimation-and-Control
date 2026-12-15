function y = Rotational_Kinematic(u)
%ROTATIONAL_KINEMATIC Body angular rates to 3-2-1 Euler angle derivatives.
% u = [p q r phi theta]; pqr are body rates [rad/s], angles are radians.
% Output y = [phi_dot; theta_dot; psi_dot] [rad/s].
% Euler angles become singular at pitch theta = +/- pi/2.

pqr = [u(1); u(2); u(3)];
phi = u(4);
theta = u(5);

Rot_Kine_M = [1, sin(phi)*tan(theta), cos(phi)*tan(theta);
              0, cos(phi),           -sin(phi);
              0, sin(phi)/cos(theta), cos(phi)/cos(theta)];

y = Rot_Kine_M*pqr;
end
