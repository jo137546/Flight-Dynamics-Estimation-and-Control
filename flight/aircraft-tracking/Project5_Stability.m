function result = Project5_Stability(eq,kn,k,p)
% Local stability of the implemented boundary-layer controller at trim.
% No actuator clips at trim; each normalized error y_i is strictly inside
% (-1,1). The heading eigenvalue decouples from the V/gamma 2-by-2 block.
b = p.phi./p.lambda;
y = (eq-p.target)./b;
V = eq(1,:);
gam = eq(2,:);
c2 = 2*p.eta(2);   % D_22 = D_33 = 0.5 for Project 5
c3 = 2*p.eta(3);
h = p.g*cos(gam)./V;
qS = 0.5*p.rho*p.S*V.^2;
F = p.g*p.W*max(p.kRange)*(max(p.knRange)*max(abs(p.loadLimits)))^2./qS;
H = p.g*p.W*k.*kn.^2./qS;
z = cos(gam)./kn; % trim vertical command

% Inside the layers, z = cos(gamma)*(1-y_2) - V*c2*y_2/g.
% V_dot = -(F+eta1)*y_1 - H*(z^2+lateralCommand^2).
% gamma_dot = (kn-1)*h - kn*(h+c2)*y_2; chi_dot = -kn*c3*y_3.
% At trim y_3=0, so the derivative of the squared lateral command is zero.
zGamma = -sin(gam).*(1-y(2,:))-(cos(gam)+V*c2/p.g)/b(2);
a11 = -(F+p.eta(1))/b(1)-2*p.eta(1)*y(1,:)./V+2*H.*z*c2.*y(2,:)/p.g;
a12 = -2*H.*z.*zGamma;
factor = kn-1-kn.*y(2,:);
a21 = -factor.*h./V;
a22 = -factor*p.g.*sin(gam)./V-kn.*(h+c2)/b(2);
a33 = -kn*c3/b(3);
traceVG = a11+a22;
detVG = a11.*a22-a12.*a21;
rightmostPole = max(a33, real((traceVG+sqrt(complex(traceVG.^2-4*detVG)))/2));
command = Project5_Controller(p.commandTime,eq,p);
assert(all(abs(y)<1,'all') && all(command(1,:)>0 & command(1,:)<p.thrustMax) ...
    && all(command(2,:)>p.loadLimits(1) & command(2,:)<p.loadLimits(2)) ...
    && all(abs(command(3,:))<p.bankLimit),'Trim lies on a switching or actuator limit.');
assert(all(traceVG<0 & detVG>0 & a33<0),'An implemented trim is unstable.');

% Conservative interval certificate over the entire constant-parameter box.
% At trim |y_i|<1, |kn-1-kn*y_2|<=2, |z|<=1/kn_min.
vMin = p.target(1)-b(1);
vMax = p.target(1)+b(1);
gamMax = abs(p.target(2))+b(2);
knMin = min(p.knRange);
qSmin = 0.5*p.rho*p.S*vMin^2;
qSmax = 0.5*p.rho*p.S*vMax^2;
hMin = p.g*cos(gamMax)/vMax;
hDragMax = p.g*p.W*max(p.kRange)*max(p.knRange)^2/qSmin;
fMin = p.g*p.W*max(p.kRange)*(max(p.knRange)*max(abs(p.loadLimits)))^2/qSmax;
a11Max = -(fMin+p.eta(1))/b(1)+2*p.eta(1)/vMin+2*hDragMax*c2/(knMin*p.g);
a22Max = 2*p.g*sin(gamMax)/vMin-knMin*(hMin+c2)/b(2);
a12AbsMax = 2*hDragMax/knMin*(2*sin(gamMax)+(1+vMax*c2/p.g)/b(2));
a21AbsMax = 2*p.g/vMin^2;
detMin = a11Max*a22Max-a12AbsMax*a21AbsMax;
assert(a11Max<0 && a22Max<0 && detMin>0 && max(a33)<0);
result = struct('traceVG',traceVG,'detVG',detVG,'headingPole',a33, ...
    'rightmostPole',rightmostPole,'a11Upper',a11Max,'a22Upper',a22Max, ...
    'a12AbsUpper',a12AbsMax,'a21AbsUpper',a21AbsMax,'detLower',detMin);
fprintf('Largest real pole across the tested trims: %.3f /s.\n',max(rightmostPole));
end
