function dx = Project5_Plant(x,command,kn,k,p)
% True nonlinear plant. kn and k are fixed per aircraft, one case per column.
speed = x(1,:);
gamma = x(2,:);
thrust = command(1,:);
bank = command(3,:);
actualLoad = kn.*command(2,:);
qS = 0.5*p.rho*p.S*speed.^2;
drag = qS*p.CD0 + k.*(p.W*actualLoad).^2./qS;
dx = [p.g*((thrust-drag)/p.W-sin(gamma)); ...
      (p.g./speed).*(actualLoad.*cos(bank)-cos(gamma)); ...
      p.g*actualLoad.*sin(bank)./(speed.*cos(gamma))];
end
