function guidance = Project5_Guidance(t,target,trim,p)
% Rows 1:3 are the reference, 4:6 its rate, 7:9 the trim feedforward bias.
% All columns share the assigned maneuver and have their own held trim.
tau = min(1,max(0,t/p.commandTime));
blend = tau^3*(10-15*tau+6*tau^2);
blendRate = 30*tau^2*(1-tau)^2/p.commandTime;
reference = p.x0+(target-p.x0)*blend;
referenceRate = (target-p.x0)*blendRate;
speed = p.x0(1);
gamma = p.x0(2);
qS = 0.5*p.rho*p.S*speed^2;
initialBias = [p.g*(trim(1,:)/p.W-sin(gamma)-qS*p.CD0/p.W); ...
    (p.g/speed)*(trim(2,:)-cos(gamma)); zeros(1,size(trim,2))];
guidance = [repmat([reference;referenceRate],1,size(trim,2)); ...
    (1-blend)*initialBias];
end
