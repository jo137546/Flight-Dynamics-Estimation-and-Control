function dx = Trans_Kinematic(U)
%TRANS_KINEMATIC Transform body velocity to inertial NED position rates.
% U = [u v w phi theta psi]; velocity is m/s and angles are radians.
% Body axes: x forward, y right, z down. Euler sequence is yaw-pitch-roll.
% Output dx = [north_dot; east_dot; down_dot] [m/s]. Altitude is -down.
% See CLASS_NOTES_ALIGNMENT.txt for the handwritten altitude/sign notation.

uvw = [U(1); U(2); U(3)];
phi = U(4);
theta = U(5);
psi = U(6);

cphi = cos(phi);
sphi = sin(phi);
ctheta = cos(theta);
stheta = sin(theta);
cpsi = cos(psi);
spsi = sin(psi);

% C_b_to_n = Rz(psi)*Ry(theta)*Rx(phi), a body-to-NED rotation.
Trans_Kine_M = [ctheta*cpsi, sphi*stheta*cpsi-cphi*spsi, cphi*stheta*cpsi+sphi*spsi;
                ctheta*spsi, sphi*stheta*spsi+cphi*cpsi, cphi*stheta*spsi-sphi*cpsi;
               -stheta,      sphi*ctheta,               cphi*ctheta];

dx = Trans_Kine_M*uvw;
end
