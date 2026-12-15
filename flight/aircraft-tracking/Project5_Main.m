function results = Project5_Main()
% Run from the extracted folder: results = Project5_Main;
% Base MATLAB. Figures stay open. No files are written.
p = Project5_Parameters();
knGrid = unique([linspace(p.knRange(1),p.knRange(2),9),p.nominal(1)]);
kGrid = (5:12)/100;
[knMesh,kMesh] = ndgrid(knGrid,kGrid);
kn = knMesh(:).';
k = kMesh(:).';
trim = Project5_InitialTrim(kn,k,p);
time = 0:p.step:p.stop;
nCases = numel(kn);
state = zeros(3,nCases,numel(time));
inputs = zeros(4,nCases,numel(time));
state(:,:,1) = repmat(p.x0,1,nCases);

for j = 1:numel(time)
    t = time(j);
    x = state(:,:,j);
    command = Project5_Controller(t,x,p,p.target,trim);
    inputs(:,:,j) = [command; kn.*command(2,:)];
    if j == numel(time)
        break
    end
    h = p.step;
    a = Project5_Plant(x,command,kn,k,p);
    b = closedLoop(t+h/2,x+h*a/2,kn,k,p,trim);
    c = closedLoop(t+h/2,x+h*b/2,kn,k,p,trim);
    d = closedLoop(t+h,x+h*c,kn,k,p,trim);
    state(:,:,j+1) = x + (h/6)*(a+2*b+2*c+d);
end

eq = equilibrium(kn,k,p);
stability = Project5_Stability(eq,kn,k,p);
stepSize = p.target-p.x0;
normalized = (state-p.target)./stepSize;
overshoot = 100*max(0,max(max(normalized,[],3),(eq-p.target)./stepSize));
steadyError = 100*abs((eq-p.target)./p.target);
settling = zeros(3,nCases);
for aircraft = 1:nCases
    for channel = 1:3
        outside = abs(squeeze(normalized(channel,aircraft,:)))>0.02;
        lastOutside = find(outside,1,'last');
        if abs((eq(channel,aircraft)-p.target(channel))/stepSize(channel)) > 0.02 ...
                || (~isempty(lastOutside) && lastOutside==numel(time))
            settling(channel,aircraft) = Inf;
        elseif ~isempty(lastOutside)
            settling(channel,aircraft) = time(lastOutside+1);
        end
    end
end
metrics = table(kn.',k.',settling.',overshoot.',steadyError.', ...
    'VariableNames',{'kn','k','Settling_s','Overshoot_pctStep','SteadyError_pctTarget'});
representatives = (ismember(kn,p.knRange) & ismember(k,p.kRange)) ...
    | (kn==p.nominal(1) & k==p.nominal(2));
disp('Nominal and corner cases. Vector columns are [V, gamma, chi].');
disp(metrics(representatives,:));
worst = table(max(settling,[],2),max(overshoot,[],2),max(steadyError,[],2), ...
    'RowNames',{'Speed','FlightPath','Heading'}, ...
    'VariableNames',{'Settling_s','Overshoot_pctStep','SteadyError_pctTarget'});
disp(worst);
range = [min(inputs,[],[2 3]),max(inputs,[],[2 3])];
range(1,:) = range(1,:)/p.W;
range(3,:) = rad2deg(range(3,:));
actuators = array2table(range,'RowNames',{'T_over_W','Commanded_g','Bank_deg','Actual_g'}, ...
    'VariableNames',{'Minimum','Maximum'});
disp(actuators);
qS = 0.5*p.rho*p.S*state(1,:,:).^2;
requiredCL = p.W*inputs(4,:,:)./qS;
rates = rad2deg(diff([state(2:3,:,:);inputs(3,:,:)],1,3))/p.step;
peakRates = array2table(max(abs(rates),[],[2 3]), ...
    'RowNames',{'Flight_path','Heading','Commanded_bank'}, ...
    'VariableNames',{'Peak_abs_deg_per_s'});
disp(peakRates);
fprintf('Required lift coefficient range: %.4f to %.4f\n', ...
    min(requiredCL,[],'all'),max(requiredCL,[],'all'));
passed = all(settling(:)<=35) && all(overshoot(:)<=10) && all(steadyError(:)<=2) ...
    && range(1,1)>=0 && range(1,2)<=0.4+1e-12 ...
    && all(range([2 4],1)>=-1.5) && all(range([2 4],2)<=3) ...
    && range(3,1)>=-60 && range(3,2)<=60;
assert(passed,'A tracking performance or actuator bound failed.');
fprintf('All %d fixed-parameter cases passed.\n',nCases);
nominal = find(kn==p.nominal(1) & k==p.nominal(2),1);
plotResults(time,state,inputs,p,nominal);
results = struct('time',time,'state',state,'inputs',inputs,'metrics',metrics, ...
    'equilibrium',eq,'stability',stability,'worst',worst,'actuators',actuators, ...
    'peakRates',peakRates,'requiredCL',requiredCL,'initialTrim',trim,'passed',passed);
end

function dx = closedLoop(t,x,kn,k,p,trim)
command = Project5_Controller(t,x,p,p.target,trim);
dx = Project5_Plant(x,command,kn,k,p);
end

function eq = equilibrium(kn,k,p)
% Set all state rates to zero in the unsaturated boundary layer.
eq = repmat(p.target,1,numel(kn));
errorWidth = p.phi./p.lambda;
for j = 1:12
    speed = eq(1,:);
    gamma = eq(2,:);
    qS = 0.5*p.rho*p.S*speed.^2;
    dragBound = p.g*p.W*max(p.kRange)*(max(p.knRange)*max(abs(p.loadLimits)))^2./qS;
    support = p.g*cos(gamma)./speed;
    eq(1,:) = p.target(1)-errorWidth(1)*p.g*k*p.W.*cos(gamma).^2./(qS.*(dragBound+p.eta(1)));
    eq(2,:) = p.target(2)+errorWidth(2)*(1-1./kn).*support./(support+2*p.eta(2));
end
residual = closedLoop(p.commandTime,eq,kn,k,p,Project5_InitialTrim(kn,k,p));
assert(max(abs(residual),[],'all')<1e-9,'Equilibrium residual too large.');
end

function plotResults(t,x,u,p,nominal)
stateLabels = {'Airspeed (m/s)','Flight path (deg)','Heading (deg)'};
controlLabels = {'Thrust / weight','Commanded load (g)','Bank (deg)','Realized load (g)'};
degree = 180/pi;
stateScale = [1,degree,degree];
inputScale = [1/p.W,1,degree,1];
tau = min(t/p.commandTime,1);
blend = tau.^3.*(10-15*tau+6*tau.^2);
reference = p.x0+(p.target-p.x0).*blend;
figure('Name','Project 5 tracking','Color','w');
tiledlayout(3,1,'TileSpacing','compact');
for i=1:3
    nexttile;
    data = squeeze(x(i,:,:)).'*stateScale(i);
    drawEnvelope(t,data,nominal);
    plot(t,reference(i,:)*stateScale(i),'--','Color',[0.65 0.25 0.05],'LineWidth',1);
    yline(p.target(i)*stateScale(i),'--k','Target','HandleVisibility','off');
    xline(35,':','HandleVisibility','off');
    ylabel(stateLabels{i});
    if i==1
        legend('Tested range','Nominal','Shaped reference','Location','best');
    end
end
xlabel('Time (s)');
figure('Name','Project 5 physical inputs','Color','w');
tiledlayout(2,2,'TileSpacing','compact');
limits = [0,0.4; -1.5,3; -60,60; -1.5,3];
for i=1:4
    nexttile;
    data = squeeze(u(i,:,:)).'*inputScale(i);
    drawEnvelope(t,data,nominal);
    yline(limits(i,1),':','HandleVisibility','off');
    yline(limits(i,2),':','HandleVisibility','off');
    ylabel(controlLabels{i}); xlabel('Time (s)');
end
end

function drawEnvelope(t,data,nominal)
low = min(data,[],2).';
high = max(data,[],2).';
fill([t fliplr(t)],[low fliplr(high)],[0.75 0.86 0.94],'EdgeColor','none');
hold on;
plot(t,data(:,nominal),'Color',[0.02 0.25 0.44],'LineWidth',1.6);
grid on; box off; xlim([t(1),t(end)]);
end
