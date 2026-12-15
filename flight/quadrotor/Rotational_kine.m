function y = Rotational_kine(u)
%ROTATIONAL_KINE Compatibility alias for Rotational_Kinematic.
% u = [p q r phi theta] [rad/s, rad]; output is Euler rates [rad/s].

y = Rotational_Kinematic(u);
end
