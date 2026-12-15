function y = Forces_torques(u)
%FORCES_TORQUES Compatibility wrapper for the original ten-input interface.
% u = [delta_front delta_right delta_back delta_left phi theta k1 k2 l mass].
% Angles are rad; l is m; mass is kg. This legacy interface uses g = 9.8 m/s^2.
% Output: [net body force / mass (m/s^2); body moments (N*m)].
% Use FT_Quad when gravity must be supplied explicitly.

y = FT_Quad([u(5); u(6); u(1); u(2); u(3); u(4); ...
             u(7); u(8); u(9); u(10); 9.8]);
end
