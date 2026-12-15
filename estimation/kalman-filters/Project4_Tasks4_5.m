%% Project 4 | Tasks 4 and 5
% Full forced Duffing oscillator. Run this file alone or run Project4_All.
% Crassidis and Junkins, sections 3.6 and 3.7. Project 4 Table 3 and Fig. 1.

%% Common truth, noise and initial conditions
dt = 0.1;
t = (0:3000).'*dt;
tm = t(2:end);
x0 = [2;0];
xHat0 = 0.8*x0;
P0 = 1e20*eye(2);
R = 0.1^2;
% p = [0.05, 4, 0.2, -0.5, 10, pi/2]. Hence -p4*sin(p5*t+p6) = 0.5*cos(10*t).
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
[~,truth] = ode45(@dynamics,t,x0,opts);
rng(hex2dec('190E'),'twister');
u = rand(2,numel(tm));
normal = (sqrt(-2*log(u(1,:))).*cos(2*pi*u(2,:))).';
y = truth(2:end,1) + sqrt(R)*normal;
nSub = 8;  % RK4 substeps per 0.1 s prediction

%% Task 4 | Continuous-discrete extended Kalman filter
% The nominal simulated dynamics are deterministic. Use Qc = 0 for both
% nonlinear filters. All nominal filters use the same position readings.
ekf = extendedFilter(tm,y,xHat0,P0,R,0,nSub);
plotFilter('Task 4 | EKF',tm,truth(2:end,:),ekf);

%% Task 5 | Unscented Kalman filter
% beta=2, kappa=0. Compare alpha=1 with the 0.001 baseline.
alpha = 1;
ukf = unscentedFilter(tm,y,xHat0,P0,R,alpha,nSub);
plotFilter('Task 5 | UKF',tm,truth(2:end,:),ukf);
nominal = [metrics(ekf,truth(2:end,:)); metrics(ukf,truth(2:end,:))];
nominal.Properties.RowNames = {'EKF','UKF'};
disp('All 3000 posterior updates, plus velocity RMSE from 0.2 s'); disp(nominal);
startup = table(tm(1:2),truth(2:3,2),ekf.x(1:2,2),ukf.x(1:2,2),ukf.sigma(1:2,2), ...
    'VariableNames',{'Time','TrueVelocity','EKFVelocity','UKFVelocity','UKFVelocitySigma'});
disp(startup);

%% Discussion | Change one noise or tuning assumption per trial
% First two trials change only the assumed R on the original readings.
% Next two change the physical sensor noise and use its correct R.
sensorSigmas = [.1 .1 .05 .20];
assumedSigmas = [.05 .20 .05 .20];
trials = ["Understated R";"Overstated R";"Quieter sensor";"Noisier sensor"];
sensitivity = table();
for j = 1:numel(trials)
    yTrial = truth(2:end,1) + sensorSigmas(j)*normal;
    rTrial = assumedSigmas(j)^2;
    ef = extendedFilter(tm,yTrial,xHat0,P0,rTrial,0,nSub);
    uf = unscentedFilter(tm,yTrial,xHat0,P0,rTrial,alpha,nSub);
    row = [metrics(ef,truth(2:end,:)); metrics(uf,truth(2:end,:))];
    row.Trial = repmat(trials(j),2,1);
    row.Filter = ["EKF";"UKF"];
    sensitivity = [sensitivity;row]; %#ok<AGROW>
end
disp(sensitivity);
qExample = extendedFilter(tm,y,xHat0,P0,R,10^(-1.5),nSub);
notesAlpha = unscentedFilter(tm,y,xHat0,P0,R,1e-3,nSub);
tuning = [metrics(qExample,truth(2:end,:));metrics(notesAlpha,truth(2:end,:))];
tuning.Properties.RowNames = {'EKF q from Task 3','UKF alpha baseline'};
disp(tuning);

function dx = dynamics(t,x)
    % Vectorized: each column of x is an independent state or sigma point.
    dx = [x(2,:); -0.05*x(2,:)-4*x(1,:)-0.2*x(1,:).^3+0.5*cos(10*t)];
end

function z = advance(fun,t,z,dt,n)
    h = dt/n;
    for j = 0:n-1
        tj = t+j*h;
        a = fun(tj,z);
        b = fun(tj+h/2,z+h*a/2);
        c = fun(tj+h/2,z+h*b/2);
        d = fun(tj+h,z+h*c);
        z = z+(h/6)*(a+2*b+2*c+d);
    end
end

function dz = variational(t,z,q)
    x = z(1:2);
    F = [0,1;-4-0.6*x(1)^2,-0.05];
    phi = reshape(z(3:6),2,2);
    W = reshape(z(7:10),2,2);
    dPhi = F*phi;
    dW = F*W+W*F.'+q*eye(2);
    dz = [dynamics(t,x); dPhi(:); dW(:)];
end

function out = extendedFilter(tm,y,x,P,R,q,nSub)
    dt = tm(1);
    n = numel(y);
    state = zeros(n,2); sigma = zeros(n,2);
    I = eye(2);
    for k = 1:n
        z = advance(@(t,z) variational(t,z,q),tm(k)-dt,[x;I(:);zeros(4,1)],dt,nSub);
        phi = reshape(z(3:6),2,2);
        W = reshape(z(7:10),2,2);
        prior = phi*P*phi.'+W;
        S = prior(1,1)+R;
        K = prior(:,1)/S;
        x = z(1:2)+K*(y(k)-z(1));
        x(1) = y(k)+(R/S)*(z(1)-y(k));
        % Group the Joseph factors before multiplying by the diffuse prior.
        C = [R/S,0;-K(2),1];
        B = C*phi;
        P = B*P*B.'+C*W*C.'+R*(K*K.');
        P = (P+P.')/2;
        state(k,:) = x.'; sigma(k,:) = sqrt(diag(P)).';
    end
    out = struct('x',state,'sigma',sigma);
end

function out = unscentedFilter(tm,y,x,P,R,alpha,nSub)
    dt = tm(1);
    n = numel(y);
    state = zeros(n,2); sigma = zeros(n,2);
    A = [0,1;-4,-0.05];
    phi = expm(A*dt);
    inputMap = A\((phi-eye(2))*[0;1]);
    w = 1/(4*alpha^2); % L=2, kappa=0; four equal off-center weights
    for k = 1:n
        L = sqrt(2)*alpha*chol(P,'lower');
        pts = [x,x+L,x-L];
        t0 = tm(k)-dt;
        if k<=2
            [Y,c,cubicCoeff] = startupMap(pts,t0,dt,k,phi,inputMap);
        else
            Y = advance(@dynamics,t0,pts,dt,nSub);
            c = 0;
        end
        % Work in (predicted position, v-c*position); c=0 after startup.
        % This linear coordinate choice leaves the unscented update identical.
        D = Y(:,2:end)-Y(:,1);
        offset = w*((D(:,1)+D(:,3))+(D(:,2)+D(:,4)));
        if k<=2
            % For symmetric sigma points, E[x^3] = mean(x)^3+3*mean(x)*Pxx.
            % The exact weighted mean avoids subtracting nearly equal cubes.
            offset = -0.6*x(1)*P(1,1)*cubicCoeff;
        end
        pred = Y(:,1)+offset;
        % Equivalent to the usual centered covariance sum for beta=2.
        E = [sqrt(w)*D,sqrt(2-alpha^2)*offset];
        priorVar = E(1,:)*E(1,:).';
        S = priorVar+R;
        gainR = (E(2,:)*E(1,:).')/S;
        pos = y(k)+(R/S)*(pred(1)-y(k));
        vel = pred(2)+gainR*(y(k)-pred(1))+c*pos;
        x = [pos;vel];
        posCols = (R/S)*E(1,:);
        velCols = (E(2,:)-gainR*E(1,:))+c*posCols;
        measCol = sqrt(R)*[priorVar/S;gainR+c*priorVar/S];
        postCols = [[posCols;velCols],measCol];
        P = postCols*postCols.';
        state(k,:) = x.'; sigma(k,:) = sqrt(diag(P)).';
    end
    out = struct('x',state,'sigma',sigma);
end

function [Y,c,cubicCoeff] = startupMap(X,t,dt,k,phi,b)
    % One exponential-Euler step on each of the first two intervals.
    % Integrate the linear part exactly, hold cubic force at each point's
    % starting displacement, and sample the known periodic force at midpoint.
    % Both intervals use the full cubic and forcing coefficients.
    g = -0.2*X(1,:).^3+0.5*cos(10*(t+dt/2));
    pos = phi(1,:)*X+b(1)*g;
    % Form the residual velocity directly, before enormous terms cancel.
    if k==1
        c = b(2)/b(1);
        residual = (phi(2,:)-c*phi(1,:))*X;
        cubicCoeff = [b(1);0];
    else
        c = phi(2,2)/phi(1,2);
        cubicCoeff = [b(1);b(2)-c*b(1)];
        residual = (phi(2,1)-c*phi(1,1))*X(1,:)+cubicCoeff(2)*g;
    end
    Y = [pos;residual];
end

function row = metrics(out,truth)
    e = out.x-truth;
    rmse = sqrt(mean(e.^2,1));
    outside = sum(abs(e)>3*out.sigma,1);
    row = table(rmse(1),rmse(2),sqrt(mean(e(2:end,2).^2)),outside(1),outside(2), ...
        'VariableNames',{'PositionRMSE','VelocityRMSE','VelocityRMSEFrom02s', ...
        'PositionOutside3Sigma','VelocityOutside3Sigma'});
end

function plotFilter(label,tm,truth,out)
    names = {'Position','Velocity'};
    err = out.x-truth;
    figure('Name',label,'Color','w'); tiledlayout(3,2,'TileSpacing','compact');
    for j = 1:2
        nexttile(j);
        plot(tm,truth(:,j),'k',tm,out.x(:,j),'--'); grid on
        ylabel(names{j}); xlabel('Time (s)'); legend('Truth','Estimate');
        nexttile(j+2);
        plot(tm,truth(:,j),'k',tm,out.x(:,j),'--o','MarkerSize',2); grid on
        xlim([0 3]); xlabel('Time (s)'); ylabel(names{j}); title('First 3 seconds');
        nexttile(j+4);
        plot(tm,err(:,j)./out.sigma(:,j),'k','DisplayName','Posterior error'); hold on
        for level = 1:3
            yline(level,'--','Color',[.48 .16 .12],'HandleVisibility','off');
            yline(-level,'--','Color',[.48 .16 .12],'HandleVisibility','off');
        end
        grid on; xlabel('Time (s)'); ylabel([names{j},' error / sigma']);
    end
    sgtitle(label);
    figure('Name',[label,' | Dimensional errors'],'Color','w');
    tiledlayout(2,1,'TileSpacing','compact');
    for j = 1:2
        nexttile; start = j; rows = start:numel(tm);
        plot(tm(rows),err(rows,j),'k','DisplayName','Estimate minus truth'); hold on
        for level = 1:3
            p = plot(tm(rows),level*out.sigma(rows,j),'--','DisplayName',sprintf('+/- %d sigma',level));
            plot(tm(rows),-level*out.sigma(rows,j),'--','Color',p.Color,'HandleVisibility','off');
        end
        grid on; legend('Location','best'); xlabel('Time (s)'); ylabel([names{j},' error']);
        title(sprintf('Starting at t = %.1f s',tm(start)));
    end
    sgtitle([label,' | Dimensional errors and posterior uncertainty']);
end
