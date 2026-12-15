%% Project 4 | Tasks 2 and 3
% Run the whole script. It opens MATLAB figures and prints summary tables.
% The Task 1 script is not required. Both tasks reuse its measurement noise.

%% Common oscillator and measurement setup
dt = 0.1;
N = 3000;
t = (0:N).' * dt;
tm = t(2:end);
p1 = 0.05;
p2 = 4;
A = [0, 1; -p2, -p1];
H = [1, 0];
R = 0.1^2;
x0 = [2; 0];
xHat0 = 0.8*x0;
P0 = 1e20*eye(2);
rng(hex2dec('190E'),'twister');
u = rand(2,N);
noise = (sqrt(R)*sqrt(-2*log(u(1,:))).*cos(2*pi*u(2,:))).';

% A and the sampling interval are constant. Integrate the continuous
% transition and unit-intensity covariance ODEs once on [0,dt].
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
I = eye(2);
[~,flow] = ode45(@(s,z) intervalFlow(s,z,A),[0 dt],[I(:); zeros(4,1)],opts);
Phi = reshape(flow(end,1:4),2,2);
W = reshape(flow(end,5:8),2,2);
W = (W + W.')/2;
assert(norm(Phi - expm(A*dt),'fro') < 1e-9,'Check the continuous transition.');

%% Task 2 | Continuous linear prediction and discrete measurement updates
% Eq. (1) with p3 through p6 zero. The first measurement is at 0.1 s.
[~,truth2] = ode45(@(~,x) A*x,t,x0,opts);
y2 = truth2(2:end,:)*H.' + noise;
[estimate2,sigma2] = cdFilter(y2,Phi,W,0,H,R,xHat0,P0);
error2 = estimate2(2:end,:) - truth2(2:end,:);
rmse2 = sqrt(mean(error2.^2,1));
z2 = abs(error2./sigma2);
summary2 = table(rmse2.',max(z2,[],1).',sum(z2>3,1).', ...
    'VariableNames',{'RMSE','PeakAbsErrorInSigma','CountOutside3Sigma'}, ...
    'RowNames',{'Position','Velocity'});
disp('Task 2: linear truth, q = 0'); disp(summary2);
plotTask('Task 2',t,truth2,estimate2,sigma2);

%% Task 3 | Cubic truth and process-noise tuning
% Restore p3 in the simulated truth. The estimator still uses the Task 2
% linear model. Qc = q*I describes estimator uncertainty per unit time.
p3 = 0.2;
cubicODE = @(~,x) [x(2); -p1*x(2) - p2*x(1) - p3*x(1)^3];
[~,truth3] = ode45(cubicODE,t,x0,opts);
y3 = truth3(2:end,:)*H.' + noise;

qGrid = [0; 10.^(-6:0.5:0).'];
stateScales = [x0(1), sqrt(p2)*x0(1)];    % 2 for position, 4 for velocity
rmseGrid = zeros(numel(qGrid),2);
outsideGrid = zeros(numel(qGrid),2);
for j = 1:numel(qGrid)
    [estimate,sigma] = cdFilter(y3,Phi,W,qGrid(j),H,R,xHat0,P0);
    e = estimate(2:end,:) - truth3(2:end,:);
    rmseGrid(j,:) = sqrt(mean(e.^2,1));
    outsideGrid(j,:) = sum(abs(e) > 3*sigma,1);
end
score = sqrt(mean((rmseGrid./stateScales).^2,2));
% Rank by total three-sigma excursions, then by balanced RMSE. Thus any
% candidate with full coverage takes precedence over one with excursions.
[~,order] = sortrows([sum(outsideGrid,2),score],[1 2]);
selected = order(1);
[~,accuracyOnly] = min(score);
qSelected = qGrid(selected);
tuning3 = table(qGrid,rmseGrid(:,1),rmseGrid(:,2),score, ...
    outsideGrid(:,1),outsideGrid(:,2),'VariableNames', ...
    {'q','PositionRMSE','VelocityRMSE','ScaledRMSE','PositionOutside','VelocityOutside'});
disp('Task 3: same nonlinear truth and readings for every q'); disp(tuning3);
fprintf('Lowest scaled RMSE at q = %.7g; selected q = %.7g.\n',qGrid(accuracyOnly),qSelected);
[estimate3,sigma3] = cdFilter(y3,Phi,W,qSelected,H,R,xHat0,P0);
error3 = estimate3(2:end,:) - truth3(2:end,:);
z3 = abs(error3./sigma3);
summary3 = table(rmseGrid(selected,:).',max(z3,[],1).',outsideGrid(selected,:).', ...
    'VariableNames',summary2.Properties.VariableNames,'RowNames',{'Position','Velocity'});
disp('Task 3: selected covariance'); disp(summary3);
plotTask(sprintf('Task 3 (q = %.5g)',qSelected),t,truth3,estimate3,sigma3);

function dz = intervalFlow(~,z,A)
    % Fdot = A*F, F(0) = I. Wdot = A*W + W*A' + I, W(0) = 0.
    F = reshape(z(1:4),2,2);
    W = reshape(z(5:8),2,2);
    dF = A*F;
    dW = A*W + W*A.' + eye(2);
    dz = [dF(:); dW(:)];
end

function [estimate,sigma] = cdFilter(y,Phi,W,q,H,R,xHat0,P)
    n = numel(y);
    estimate = zeros(n+1,2);
    estimate(1,:) = xHat0.';
    sigma = zeros(n,2);
    Qd = q*W;
    I = eye(2);
    for k = 1:n
        xMinus = Phi*estimate(k,:).';
        Pminus = Phi*P*Phi.' + Qd;
        K = (Pminus*H.')/(H*Pminus*H.' + R);
        estimate(k+1,:) = (xMinus + K*(y(k) - H*xMinus)).';

        % Joseph update, grouped before multiplying by the 1e20 prior.
        C = I - K*H;
        B = C*Phi;
        P = B*P*B.' + C*Qd*C.' + K*R*K.';
        P = (P + P.')/2;
        sigma(k,:) = sqrt(diag(P)).';
    end
end

function plotTask(task,t,truth,estimate,sigma)
    names = {'Position','Velocity'};
    figure('Name',[task ' | State estimates'],'Color','w');
    tiledlayout(2,2,'TileSpacing','compact');
    for i = 1:2
        for stopTime = [t(end), 5]
            nexttile
            plot(t,truth(:,i),'k','LineWidth',1.2); hold on
            plot(t,estimate(:,i),'--','LineWidth',1.1);
            xlim([0 stopTime]); grid on; xlabel('Time (s)'); ylabel(names{i});
            title(sprintf('%s, first %g s',names{i},stopTime));
            legend('Truth','Estimate');
        end
    end
    sgtitle([task ' | Estimated states']);

    tm = t(2:end);
    err = estimate(2:end,:) - truth(2:end,:);
    figure('Name',[task ' | Posterior errors'],'Color','w');
    tiledlayout(2,2,'TileSpacing','compact');
    for i = 1:2
        % The first velocity uncertainty is about 1e10. Its standardized
        % panel and the printed coverage metrics include the first sample.
        first = 1 + (i==2);
        rows = first:numel(tm);
        nexttile
        bands(tm(rows),err(rows,i),sigma(rows,i));
        ylabel([names{i} ' error']); title(sprintf('From %.1f s',tm(first)));
        nexttile
        bands(tm,err(:,i)./sigma(:,i),ones(size(tm)));
        ylabel([names{i} ' error / sigma']); title('All 3000 updates');
    end
    sgtitle([task ' | Error and posterior bounds']);
end

function bands(t,e,sigma)
    plot(t,e,'k','LineWidth',1,'DisplayName','Estimate - truth'); hold on
    colors = [0.13 0.49 0.62; 0.74 0.46 0.05; 0.73 0.20 0.23];
    for j = 1:3
        plot(t,j*sigma,'--','Color',colors(j,:),'DisplayName',sprintf('\\pm%d\\sigma',j));
        plot(t,-j*sigma,'--','Color',colors(j,:),'HandleVisibility','off');
    end
    grid on; xlabel('Time (s)'); legend('Location','best');
end
