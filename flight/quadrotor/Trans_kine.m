function y = Trans_kine(U)
%TRANS_KINE Compatibility alias for Trans_Kinematic.
% U = [u v w phi theta psi] [m/s, rad]; output is NED velocity [m/s].

y = Trans_Kinematic(U);
end
