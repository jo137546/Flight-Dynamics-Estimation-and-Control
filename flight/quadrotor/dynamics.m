function dy = dynamics(U)
%DYNAMICS Rigid-body translational and rotational dynamics in body axes.
% U = [u v w p q r fb_x fb_y fb_z tau_x tau_y tau_z Jx Jy Jz].
% uvw: m/s; pqr: rad/s; fb: net force / mass, including gravity [m/s^2];
% tau: N*m; J: principal inertias [kg*m^2].
% Output = [u_dot v_dot w_dot p_dot q_dot r_dot]' [m/s^2; rad/s^2].
% The separate simplified model on p.7 is not used here.

u = U(1);
v = U(2);
w = U(3);
p = U(4);
q = U(5);
r = U(6);
fb = [U(7); U(8); U(9)];
tau_x = U(10);
tau_y = U(11);
tau_z = U(12);
Jx = U(13);
Jy = U(14);
Jz = U(15);

% The body frame rotates: v_body_dot = fb - cross(omega, v_body).
d_uvw = fb + [r*v - q*w;
              p*w - r*u;
              q*u - p*v];

% Euler's equation: J*omega_dot = tau - cross(omega, J*omega).
% J is diagonal because the selected body axes are principal axes.
d_pqr = [(tau_x + (Jy - Jz)*q*r)/Jx;
         (tau_y + (Jz - Jx)*p*r)/Jy;
         (tau_z + (Jx - Jy)*p*q)/Jz];

dy = [d_uvw; d_pqr];
end
