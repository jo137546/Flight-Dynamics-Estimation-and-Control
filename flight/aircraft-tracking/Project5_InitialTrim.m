function trim = Project5_InitialTrim(kn,k,p)
% Test plant setup: actuator readings from a steady, wings-level climb.
% On an aircraft use the held thrust (N) and commanded normal load directly.
qS = 0.5*p.rho*p.S*p.x0(1)^2;
lift = p.W*cos(p.x0(2));
thrust = p.W*sin(p.x0(2))+qS*p.CD0+k.*lift^2/qS;
loadCommand = cos(p.x0(2))./kn;
trim = [thrust;loadCommand];
end
