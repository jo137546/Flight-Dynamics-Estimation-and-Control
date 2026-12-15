%% Project 4, Task 1 | Discrete-time linear Kalman filter
% Crassidis and Junkins, Optimal Estimation of Dynamic Systems, 2nd ed.,
% section 3.3, Table 3.1 (printed p. 148).
% Run this script to display the figures and the three-sigma coverage check.

%% Task 1.1 | Exact discrete dynamics and simulated position measurements
dt = 0.1;
N = 3000;
t = (0:N)*dt;                     % Truth includes t = 0
tm = t(2:end);                    % First measurement is at t = 0.1 s
p1 = 0.05;
p2 = 4;
A = [0, 1; -p2, -p1];              % p3 through p6 are zero
Phi = expm(A*dt);
H = [1, 0];                       % Sensor measures only position
R = 0.1^2;                        % Position measurement variance

xTrue = zeros(2,N+1);
xTrue(:,1) = [2; 0];
for k = 1:N
    xTrue(:,k+1) = Phi*xTrue(:,k);
end

% Box-Muller converts independent uniforms into Gaussian noise. A fixed
% seed and explicit transform make the data reproducible across languages.
rng(hex2dec('190E'),'twister');
u = rand(2,N);
noise = sqrt(R)*sqrt(-2*log(u(1,:))).*cos(2*pi*u(2,:));
y = H*xTrue(:,2:end) + noise;

figure('Name','Task 1.1 | Truth and position measurements','Color','w');
tiledlayout(2,2,'TileSpacing','compact');
nexttile; plot(t,xTrue(1,:)); grid on
xlabel('Time (s)'); ylabel('Position x'); title('True position');
nexttile; plot(t,xTrue(2,:)); grid on
xlabel('Time (s)'); ylabel('Velocity dx/dt'); title('True velocity');
nexttile; plot(xTrue(1,:),xTrue(2,:)); grid on
xlabel('Position x'); ylabel('Velocity dx/dt'); title('Phase portrait');
hold on; plot(xTrue(1,1),xTrue(2,1),'o','DisplayName','Initial state');
nexttile
plot(tm,y,'.','Color',[0.52 0.60 0.72],'MarkerSize',4);
hold on; plot(t,xTrue(1,:),'k','LineWidth',1);
grid on; xlabel('Time (s)'); ylabel('Position x');
title('Position measurements and truth'); legend('Measurement','Truth');

%% Task 1.2 | Predict to each measurement time, then correct the estimate
xHat = zeros(2,N+1);
xHat(:,1) = 0.8*xTrue(:,1);
P = 1e20*eye(2);                  % Posterior at t = 0 (initial guess)
sigma = zeros(2,N);               % Posterior standard deviations at tm

for k = 1:N
    xMinus = Phi*xHat(:,k);
    Pminus = Phi*P*Phi.';          % Q = 0
    K = (Pminus*H.')/(H*Pminus*H.' + R);
    innovation = y(k) - H*xMinus;
    xHat(:,k+1) = xMinus + K*innovation;

    % Joseph update: (I-KH)*Pminus*(I-KH)' + K*R*K'.
    % Since Q = 0, Pminus = Phi*P*Phi'. Group the factors before
    % multiplying by P to retain precision with the very large prior.
    B = (eye(2) - K*H)*Phi;
    P = B*P*B.' + K*R*K.';
    P = (P + P.')/2;
    sigma(:,k) = sqrt(diag(P));
end

stateError = xHat(:,2:end) - xTrue(:,2:end);   % Error sign convention
standardizedError = stateError./sigma;
maxSigma = max(abs(standardizedError),[],2);
outside3Sigma = sum(abs(standardizedError) > 3,2);
rmse = sqrt(mean(stateError.^2,2));
disp('Exact discrete transition matrix Phi:'); disp(Phi);
disp(table(rmse,maxSigma,outside3Sigma, ...
    'VariableNames',{'RMSE','MaxAbsErrorInSigma','SamplesOutside3Sigma'}, ...
    'RowNames',{'Position','Velocity'}));
fprintf('Velocity posterior standard deviation at %.1f s: %.6g\n',tm(1),sigma(2,1));
fprintf('Velocity posterior standard deviation at %.1f s: %.6g\n',tm(2),sigma(2,2));
fprintf('Coverage evaluated at all %d measurement times.\n',N);

names = {'Position','Velocity'};
figure('Name','Task 1.2 | Estimated states','Color','w');
tiledlayout(2,2,'TileSpacing','compact');
for j = 1:2
    for horizon = [t(end), 5]
        nexttile
        plot(t,xTrue(j,:),'k-','LineWidth',1.25); hold on
        plot(t,xHat(j,:),'--','Color',[0.04 0.44 0.70],'LineWidth',1);
        xlim([0 horizon]); grid on
        xlabel('Time (s)'); ylabel(names{j});
        title(sprintf('%s, first %g s',names{j},horizon));
        legend('Truth','Estimate');
    end
end

figure('Name','Task 1.2 | Posterior errors and covariance bounds','Color','w');
tiledlayout(2,2,'TileSpacing','compact');
for j = 1:2
    % The first velocity uncertainty is about 1e10. Show the dimensional
    % velocity error from the second update so its bounds are legible.
    % The standardized panels and coverage table include every update.
    first = j;                    % Position starts at k=1, velocity at k=2
    samples = first:N;
    nexttile
    plotBands(tm(samples),stateError(j,samples),sigma(j,samples));
    ylabel([names{j} ' error']);
    title(sprintf('%s error, t >= %.1f s',names{j},tm(first)));
    nexttile
    plotBands(tm,standardizedError(j,:),ones(1,N));
    ylabel('Error / posterior standard deviation');
    title([names{j} ', all updates']);
end

function plotBands(time,errorHistory,sigmaHistory)
    plot(time,errorHistory,'k','LineWidth',1.1,'DisplayName','Estimate - truth');
    hold on
    colors = [0.18 0.50 0.64; 0.77 0.50 0.09; 0.72 0.25 0.26];
    for n = 1:3
        plot(time,n*sigmaHistory,'--','Color',colors(n,:), ...
            'DisplayName',sprintf('\\pm%d\\sigma',n));
        plot(time,-n*sigmaHistory,'--','Color',colors(n,:), ...
            'HandleVisibility','off');
    end
    grid on; xlabel('Time (s)'); legend('Location','best');
end
