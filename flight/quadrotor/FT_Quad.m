function FT = FT_Quad(U)
%FT_QUAD Rotor forces and moments for the quadrotor's body axes.
% U = [phi theta delta1 delta2 delta3 delta4 k1 k2 l mass g].
% Angles are radians; l is m; mass is kg; g is m/s^2.
% Rotor order is front, right, back, left. delta_i = Omega_i^2 [rad^2/s^2].
% k1 is N/(rad/s)^2 and k2 is N*m/(rad/s)^2; Omega_i is rotor speed.
% Body axes: x forward, y right, z down. Positive thrust acts along -z.
% FT(1:3) = net body force / mass [m/s^2], including gravity.
% FT(4:6) = roll, pitch, yaw moments [N*m].

phi = U(1);
theta = U(2);
delta = [U(3); U(4); U(5); U(6)];
k1 = U(7);
k2 = U(8);
l = U(9);
mass = U(10);
g = U(11);

% Map rotor commands to upward thrust magnitude and body-axis moments.
FTM = [k1,    k1,     k1,    k1;
       0,    -l*k1,   0,     l*k1;
       l*k1, 0,     -l*k1,   0;
      -k2,    k2,    -k2,    k2];
Prop_FT = FTM*delta;
F = Prop_FT(1);
torques = Prop_FT(2:4);

% Rotate gravity from NED into body axes, then add rotor thrust / mass.
fb = [-g*sin(theta);
       g*cos(theta)*sin(phi);
       g*cos(theta)*cos(phi) - F/mass];

FT = [fb; torques];
end
