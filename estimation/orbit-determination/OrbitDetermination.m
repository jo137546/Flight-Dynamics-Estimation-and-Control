function results = OrbitDetermination(makePlots)
% OrbitDetermination  Ground-station orbit determination, Project 5.
% Run: results = OrbitDetermination;
% Or:  results = OrbitDetermination(false);   % compute without figures
% State columns are [x y z vx vy vz] in km and km/s. Angles are radians.
% Filter state histories are 6-by-N and covariance histories are 6-by-6-by-N.
% No external files or toolboxes are required. No files are written.
if nargin == 0
    makePlots = true;
end
cfg.mu = 398600.4415;             % km^3/s^2
cfg.radius = 6378.137;            % km, spherical Earth, sea-level station
cfg.latitude = deg2rad(5);
cfg.theta0 = deg2rad(10);
cfg.omega = 7.2921159e-5;         % rad/s
cfg.step = 2;                     % internal RK4 step, s
cfg.sigma = [1; deg2rad(0.01); deg2rad(0.01)];
cfg.R = diag(cfg.sigma.^2);
cfg.seed = hex2dec('190E');
cfg.alpha = 1e-3;
cfg.kappa = 0;
cfg.beta = 2;
t = 0:10:1000;
xTrue0 = [7000; 1000; 200; 4; 7; 2];
guess = [6990; 1; 1; 1; 1; 1];
P0 = diag([1000 1000 1000 5 5 5].^2);

% Generate a single measurement arc for every estimator.
truth = stateArc(t,xTrue0,cfg);
clean = zeros(3,numel(t));
for k = 1:numel(t)
    clean(:,k) = observe(t(k),truth(:,k),cfg);
end
measurements = clean + cfg.sigma .* normalSamples(numel(clean),cfg.seed,3);
measurements(2,:) = wrapAz(measurements(2,:));

% Required runs. Both sequential filters take their first update at t=0.
batch = fitInitial(t,measurements,guess,cfg);
batch.trajectory = stateArc(t,batch.x0,cfg);
ekf = filterArc('EKF',t,measurements,guess,P0,cfg,true);
ukf = filterArc('UKF',t,measurements,guess,P0,cfg,true);

% Startup sensitivity: fit only 0:10:50 s, then process data from 60 s onward.
nStart = 6;
early = fitInitial(t(1:nStart),measurements(:,1:nStart),guess,cfg);
aug = [early.x0; reshape(eye(6),36,1)];
for k = 2:nStart
    aug = advance(aug,t(k)-t(k-1),cfg,true);
end
phi = reshape(aug(7:end),6,6);
Pstart = symmetric(phi*early.P0*phi.');
late = nStart:numel(t);
warmEKF = filterArc('EKF',t(late),measurements(:,late),aug(1:6),Pstart,cfg,false);
warmUKF = filterArc('UKF',t(late),measurements(:,late),aug(1:6),Pstart,cfg,false);

batch.error0 = batch.x0 - xTrue0;
ekf = summarize(ekf,truth);
ukf = summarize(ukf,truth);
warmEKF = summarize(warmEKF,truth(:,late));
warmUKF = summarize(warmUKF,truth(:,late));
fprintf('GLSDC accepted updates: %d. Final weighted SSE %.6f, SSE/dof %.6f.\n', ...
    numel(batch.cost)-1,batch.cost(end),batch.cost(end)/(numel(measurements)-6));
disp(table(["x";"y";"z";"vx";"vy";"vz"],xTrue0,batch.x0,batch.error0, ...
    sqrt(diag(batch.P0)),'VariableNames',{'State','True','Fit','FitMinusTrue','OneSigma'}))
metric = [ekf.metrics; ukf.metrics; warmEKF.metrics; warmUKF.metrics];
disp(array2table(metric,'VariableNames',{'FinalPos_km','FinalVel_mps', ...
    'RMSPos_km','RMSVel_mps','Inside3Sigma_pct'}, ...
    'RowNames',{'Direct EKF','Direct UKF','Early arc EKF','Early arc UKF'}))
results = struct('config',cfg,'time',t,'truth',truth,'clean',clean, ...
    'measurements',measurements,'guess',guess,'priorCovariance',P0, ...
    'batch',batch,'ekf',ekf,'ukf',ukf,'earlyBatch',early, ...
    'earlyEKF',warmEKF,'earlyUKF',warmUKF);
if makePlots
    figure('Name','Measurements and GLSDC');
    tiledlayout(2,2,'TileSpacing','compact');
    names = {'Range (km)','Azimuth (deg)','Elevation (deg)'};
    factors = [1,180/pi,180/pi];
    for j = 1:3
        nexttile
        plot(t,clean(j,:)*factors(j),'k-',t,measurements(j,:)*factors(j),'.');
        xlabel('Time (s)'); ylabel(names{j}); grid on
        legend('Truth','Measurement','Location','best');
    end
    nexttile
    semilogy(0:numel(batch.cost)-1,batch.cost,'o-');
    xlabel('Accepted updates'); ylabel('Weighted squared residual'); grid on
    plotErrors(ekf,'EKF from assigned guess');
    plotErrors(ukf,'UKF from assigned guess');
    plotErrors(warmEKF,'EKF with first six observations fitted together');
    plotErrors(warmUKF,'UKF with first six observations fitted together');
end
end

function X = stateArc(t,x,cfg)
X = zeros(6,numel(t));
X(:,1) = x;
for k = 2:numel(t)
    X(:,k) = advance(X(:,k-1),t(k)-t(k-1),cfg,false);
end
end

function X = advance(X,interval,cfg,withSTM)
% RK4 supports a single augmented column or several state-only sigma points.
n = ceil(interval/cfg.step);
if n == 0, return; end
h = interval/n;
for j = 1:n
    d1 = derivative(X,cfg.mu,withSTM);
    d2 = derivative(X+0.5*h*d1,cfg.mu,withSTM);
    d3 = derivative(X+0.5*h*d2,cfg.mu,withSTM);
    d4 = derivative(X+h*d3,cfg.mu,withSTM);
    X = X+h/6*(d1+2*d2+2*d3+d4);
end
end

function dX = derivative(X,mu,withSTM)
r = X(1:3,:);
radius = sqrt(sum(r.^2,1));
dX = [X(4:6,:); -mu*r./radius.^3];
if withSTM
    G = mu/radius^3*(3*(r*r.')/radius^2-eye(3));
    F = [zeros(3),eye(3);G,zeros(3)];
    dX = [dX; reshape(F*reshape(X(7:end),6,6),36,1)];
end
end

function [z,H] = observe(t,X,cfg)
theta = cfg.theta0 + cfg.omega*t;
cp = cos(cfg.latitude); sp = sin(cfg.latitude);
ct = cos(theta); st = sin(theta);
C = [cp*ct,cp*st,sp; -st,ct,0; -sp*ct,-sp*st,cp];
station = cfg.radius*C(1,:).';
uen = C*(X(1:3,:)-station);
u = uen(1,:); e = uen(2,:); n = uen(3,:);
d = hypot(e,n); rho = hypot(u,d);
z = [rho; atan2(e,n); atan2(u,d)];
if nargout > 1
    % Instantaneous measurement partials in UEN, followed by the ECI rotation.
    if d <= 1e-10 || rho <= 1e-10
        error('Range/azimuth Jacobian undefined at this station geometry.');
    end
    D = [u/rho, e/rho, n/rho; 0, n/d^2, -e/d^2; ...
         d/rho^2, -u*e/(d*rho^2), -u*n/(d*rho^2)];
    H = [D*C,zeros(3)];
end
end

function out = wrapAz(a)
out = mod(a+pi,2*pi)-pi;
end

function d = obsDiff(a,b)
d = a-b;
d(2,:) = wrapAz(d(2,:));
end

function out = normalSamples(n,seed,nRow)
% Park-Miller uniforms and Box-Muller normals give a reproducible noise arc.
nPair = ceil(n/2);
u = zeros(2,nPair);
for j = 1:numel(u)
    seed = mod(16807*seed,2147483647);
    u(j) = seed/2147483647;
end
radius = sqrt(-2*log(u(1,:)));
angle = 2*pi*u(2,:);
z = [radius.*cos(angle); radius.*sin(angle)];
out = reshape(z(1:n),nRow,[]);
end

function fit = fitInitial(t,z,x,cfg)
history = zeros(31,1);
for it = 1:31
    [v,A] = batchResidual(t,z,x,cfg);
    J = v.'*v;
    history(it) = J;
    [Q,U] = qr(A,0);
    if rcond(U) < 1e-12, error('Batch sensitivity has insufficient rank.'); end
    correction = U\(Q.'*v);
    % Position in km, velocity in km/s. Equivalent to 1 mm and 1 um/s.
    if max(abs(correction)./[ones(3,1);0.001*ones(3,1)]) < 1e-6
        B = U\eye(6);
        fit = struct('x0',x,'P0',symmetric(B*B.'),'cost',history(1:it));
        return
    end
    if it == 31, break; end
    accepted = false;
    for halve = 0:19
        candidate = x + 2^(-halve)*correction;
        vTrial = batchResidual(t,z,candidate,cfg);
        if vTrial.'*vTrial <= J + 32*eps(J)
            x = candidate; accepted = true; break
        end
    end
    if ~accepted, error('GLSDC line search stopped before convergence.'); end
end
error('GLSDC exceeded 30 accepted updates.');
end

function [v,A] = batchResidual(t,z,x,cfg)
withSTM = nargout > 1;
state = x;
if withSTM
    state = [x;reshape(eye(6),36,1)];
    A = zeros(3*numel(t),6);
end
v = zeros(3*numel(t),1);
for k = 1:numel(t)
    if k > 1
        state = advance(state,t(k)-t(k-1),cfg,withSTM);
    end
    rows = 3*k-2:3*k;
    if withSTM
        [prediction,H] = observe(t(k),state(1:6),cfg);
        A(rows,:) = (H*reshape(state(7:end),6,6))./cfg.sigma;
    else
        prediction = observe(t(k),state(1:6),cfg);
    end
    v(rows) = obsDiff(z(:,k),prediction)./cfg.sigma;
end
end

function out = filterArc(method,t,z,x,P,cfg,updateFirst)
X = zeros(6,numel(t)); covariances = zeros(6,6,numel(t));
for k = 1:numel(t)
    interval = 0;
    if k > 1, interval = t(k)-t(k-1); end
    if k > 1 || updateFirst
        if strcmp(method,'EKF')
            [x,P] = ekfUpdate(t(k),interval,z(:,k),x,P,cfg);
        else
            [x,P] = ukfUpdate(t(k),interval,z(:,k),x,P,cfg);
        end
    end
    [~,flag] = chol(P);
    if flag, error('%s covariance lost definiteness at t=%g s.',method,t(k)); end
    X(:,k) = x; covariances(:,:,k) = P;
end
out = struct('time',t,'x',X,'P',covariances);
end

function [x,P] = ekfUpdate(t,interval,z,x,P,cfg)
if interval > 0
    a = advance([x; reshape(eye(6),36,1)],interval,cfg,true);
    phi = reshape(a(7:end),6,6);
    x = a(1:6); P = symmetric(phi*P*phi.');
end
[zh,H] = observe(t,x,cfg);
K = (P*H.')/(H*P*H.'+cfg.R);
x = x + K*obsDiff(z,zh);
IminusKH = eye(6)-K*H;
P = symmetric(IminusKH*P*IminusKH.'+K*cfg.R*K.');
end

function [x,P] = ukfUpdate(t,interval,z,x,P,cfg)
% Augment the six states with three measurement-noise coordinates. Q=0.
L = 9; c = cfg.alpha^2*(L+cfg.kappa); wi = 1/(2*c);
B = blkdiag(chol(P,'lower'),diag(cfg.sigma));
sigma = [x;zeros(3,1)] + sqrt(c)*[zeros(L,1),B,-B];
X = advance(sigma(1:6,:),interval,cfg,false);
Z = observe(t,X,cfg)+sigma(7:9,:);
% Anchor at the central point to avoid subtracting large weighted means.
% For off-centre offsets D and weighted mean offset m, the covariance
% equals wi*D*D' + (beta-alpha^2)*m*m', including the central weight.
dx = X(:,2:end)-X(:,1); dz = obsDiff(Z(:,2:end),Z(:,1));
mx = wi*sum(dx,2); mz = wi*sum(dz,2);
eta = cfg.beta-cfg.alpha^2;
S = wi*(dz*dz.')+eta*(mz*mz.');
Pxz = wi*(dx*dz.')+eta*(mx*mz.');
K = Pxz/S;
x = X(:,1)+mx+K*obsDiff(z,Z(:,1)+mz);
% Form the covariance of the updated deviations to avoid cancellation.
D = dx-K*dz; m = mx-K*mz;
P = symmetric(wi*(D*D.')+eta*(m*m.'));
end

function P = symmetric(P)
P = (P+P.')/2;
end

function out = summarize(out,truth)
out.error = out.x-truth;
sd = zeros(size(out.error));
for k = 1:numel(out.time)
    sd(:,k) = sqrt(diag(out.P(:,:,k)));
end
out.threeSigma = 3*sd;
out.coverageCount = sum(abs(out.error)<=out.threeSigma,2);
pos = vecnorm(out.error(1:3,:),2,1);
vel = 1000*vecnorm(out.error(4:6,:),2,1);
out.metrics = [pos(end),vel(end),sqrt(mean(pos.^2)),sqrt(mean(vel.^2)), ...
    100*sum(out.coverageCount)/numel(out.error)];
end

function plotErrors(out,figTitle)
figure('Name',figTitle);
tiledlayout(3,2,'TileSpacing','compact');
labels = {'x (km)','y (km)','z (km)','v_x (m/s)','v_y (m/s)','v_z (m/s)'};
for j = [1 4 2 5 3 6]
    nexttile
    factor = 1;
    if j > 3, factor = 1000; end
    err = factor*out.error(j,:); b = factor*out.threeSigma(j,:);
    plot(out.time,err,'b-','LineWidth',1.4); hold on
    plot(out.time,b,'--','Color',[0.72 0.24 0.05],'LineWidth',1);
    plot(out.time,-b,'--','Color',[0.72 0.24 0.05],'LineWidth',1);
    xlabel('Time (s)'); ylabel(labels{j}); grid on
    if j == 1, legend('Estimate - truth','+/-3 sigma','Location','best'); end
end
sgtitle(figTitle);
end
