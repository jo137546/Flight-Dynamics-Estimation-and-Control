function virtual = Project5_VirtualControl(x,target,p,referenceRate,bias)
% Three virtual commands, using the same fixed uncertainty bounds for every plant.
if nargin < 4
    referenceRate = zeros(3,1);
end
if nargin < 5
    bias = zeros(3,1);
end
speed = x(1,:);
gamma = x(2,:);
qS = 0.5*p.rho*p.S*speed.^2;
surface = p.lambda.*(x-target);

nominalDrift = [-p.g*(qS*p.CD0/p.W+sin(gamma)); ...
                -p.g*cos(gamma)./speed; zeros(size(speed))];
% Equivalent control tracks the moving reference and fades the held trim.
a = referenceRate-nominalDrift+bias;
% Bound on g*D_induced/W, including wing area.
maxLift = max(abs(p.loadLimits))*max(p.knRange);
dragBound = p.g*p.W*max(p.kRange)*maxLift^2./qS;
F = [dragBound; zeros(2,numel(speed))];
gain = (F+abs(bias)+p.uncertainty.*abs(a)+p.eta)./(1-p.uncertainty);
sat = max(-1,min(1,surface./p.phi));
demand = a-gain.*sat;

virtual = [(p.W/p.g)*demand(1,:); (speed/p.g).*demand(2,:); ...
           (speed.*cos(gamma)/p.g).*demand(3,:)];
end
