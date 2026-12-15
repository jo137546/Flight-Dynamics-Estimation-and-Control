function result = Run_Quadrotor_Case(case_name, engine, make_plots)
%RUN_QUADROTOR_CASE Run and check a selected trimmed flight condition.
% result = Run_Quadrotor_Case('hover');           % Simulink, with plots
% result = Run_Quadrotor_Case('spin','simulink');
% result = Run_Quadrotor_Case('sluf','matlab');   % Base MATLAB ode45
% The MATLAB route uses the same repaired force/dynamics/kinematics helpers.
% No Optimization Toolbox or Aerospace Blockset is required.

if nargin < 1 || isempty(case_name), case_name = 'hover'; end
if nargin < 2 || isempty(engine), engine = 'simulink'; end
if nargin < 3, make_plots = true; end
engine = lower(strtrim(char(engine)));

projectFolder = fileparts(mfilename('fullpath'));
previousFolder = pwd;
restoreFolder = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
cd(projectFolder); % Use these helpers even if an old copy is on the path.

P = Project2_Parameters();
C = Project2_Case(case_name, P);
trimDerivative = Project2_ODE(0, C.state0, P, C);
trimResidual = trimDerivative - C.desiredDerivative;
assert(norm(trimResidual, inf) < 1e-10, ...
    'Project2:NotAtTrim', 'The selected initial condition is not at trim.');

simOut = [];
switch engine
    case 'simulink'
        if isempty(ver('simulink'))
            error('Project2:SimulinkMissing', ...
                ['Simulink is required for this route. For the same equations ' ...
                 'in base MATLAB, call Run_Quadrotor_Case(''%s'',''matlab'').'], C.name);
        end
        model = 'Project2_Sim_V2';
        modelFile = fullfile(projectFolder, [model '.slx']);
        if bdIsLoaded(model)
            loadedFile = get_param(model, 'FileName');
            if ~strcmpi(strrep(loadedFile, '\', '/'), strrep(modelFile, '\', '/'))
                error('Project2:OtherModelLoaded', ...
                    ['Another Project2_Sim_V2 model is already open. Save and ' ...
                     'close that model, then run the corrected folder again.']);
            end
        end
        load_system(modelFile);
        simIn = Simulink.SimulationInput(model);

        % Explicit simulation inputs replace the starter's global variables.
        names = {'k1','k2','l','mt','g','J','delta','x0','a0','vel_initial','tf'};
        values = {P.k1,P.k2,P.l,P.mt,P.g,P.J,C.delta,C.position0,C.angles0, ...
                  [C.velocityBody0; C.bodyRates0],P.tf};
        for j = 1:numel(names)
            simIn = simIn.setVariable(names{j}, values{j});
        end
        simIn = simIn.setModelParameter('Solver','ode45', ...
            'StopTime',num2str(P.tf,17), 'MaxStep',num2str(P.dt,17), ...
            'RelTol',num2str(P.RelTol,17), 'AbsTol',num2str(P.AbsTol,17), ...
            'ReturnWorkspaceOutputs','on');
        simOut = sim(simIn);
        if ~isempty(simOut.ErrorMessage)
            error('Project2:SimulationFailed', ...
                'Simulink reported: %s', simOut.ErrorMessage);
        end

        positionSignal = simOut.get('POSITION');
        t = positionSignal.Time(:);
        position = series_values(positionSignal, t);
        velocity = series_values(simOut.get('UVW'), t);
        angles = [series_values(simOut.get('PHI'), t), ...
                  series_values(simOut.get('THETA'), t), ...
                  series_values(simOut.get('PSI'), t)];
        rates = series_values(simOut.get('PQR'), t);
        x = [position, velocity, angles, rates];
    case 'matlab'
        requestedTimes = (0:P.dt:P.tf)';
        if requestedTimes(end) < P.tf
            requestedTimes(end+1) = P.tf;
        end
        options = odeset('RelTol',P.RelTol, 'AbsTol',P.AbsTol, 'MaxStep',P.dt);
        [t,x] = ode45(@(time,state) Project2_ODE(time,state,P,C), ...
                     requestedTimes, C.state0, options);
    otherwise
        error('Project2:UnknownEngine', 'Choose engine ''simulink'' or ''matlab''.');
end

assert(size(x,2) == 12 && all(isfinite(x(:))), ...
    'Project2:InvalidState', 'Expected finite histories of all twelve states.');
assert(abs(t(end)-P.tf) < 1e-8, ...
    'Project2:IncompleteRun', 'The simulation did not reach its requested stop time.');

velocityEarth = zeros(numel(t),3);
for j = 1:numel(t)
    velocityEarth(j,:) = Trans_Kinematic([x(j,4:6)'; x(j,7:9)'])';
end
expected = repmat(C.state0',numel(t),1) + t*C.desiredDerivative';
errorState = x - expected;
checks.maxPositionError_m = max(sqrt(sum(errorState(:,1:3).^2,2)));
checks.maxVelocityError_mps = max(sqrt(sum(errorState(:,4:6).^2,2)));
checks.maxAngleError_deg = max(max(abs(errorState(:,7:9))))*180/pi;
checks.maxRateError_degps = max(max(abs(errorState(:,10:12))))*180/pi;
checks.maxAltitudeError_m = max(abs(-x(:,3)-P.altitude));
checks.maxTrimResidual = norm(trimResidual,inf);
checks.passed = checks.maxPositionError_m < 1e-5 && ...
                checks.maxVelocityError_mps < 1e-6 && ...
                checks.maxAngleError_deg < 1e-4 && ...
                checks.maxRateError_degps < 1e-4;

result.scenario = C;
result.parameters = P;
result.engine = engine;
result.time = t;
result.state = x;
result.positionNED = x(:,1:3);
result.altitude = -x(:,3);
result.velocityBody = x(:,4:6);
result.velocityNED = velocityEarth;
result.eulerRad = x(:,7:9);
% The continuous
% integrated angle remains in eulerRad for dynamics and trajectory checks.
result.yawWrappedRad = mod(x(:,9),2*pi);
result.bodyRatesRadps = x(:,10:12);
result.checks = checks;
result.simOut = simOut;

fprintf('\n%s | %s\n', C.title, engine);
fprintf('  Squared rotor speeds [rad^2/s^2, front right back left]: %.6f %.6f %.6f %.6f\n', C.delta);
fprintf('  Hover rotor speed [rad/s]: %.6f (%.3f rpm)\n', ...
        C.rotorSpeedRadps(1), C.rotorSpeedRadps(1)*60/(2*pi));
fprintf('  Final NED position [m]: %.6f %.6f %.6f\n', x(end,1:3));
fprintf('  Final altitude [m]: %.6f\n', result.altitude(end));
fprintf('  Final yaw [deg]: %.6f; yaw body rate [deg/s]: %.6f\n', ...
        x(end,9)*180/pi, x(end,12)*180/pi);
fprintf('  Final wrapped heading [deg, 0 to 360): %.6f\n', ...
        result.yawWrappedRad(end)*180/pi);
fprintf('  Maximum position error from analytical trim path [m]: %.3g\n', ...
        checks.maxPositionError_m);
fprintf('  Maximum angle error from analytical trim path [deg]: %.3g\n', ...
        checks.maxAngleError_deg);
if ~checks.passed
    warning('Project2:TrimDrift', ...
        'The motion differs from the analytical trim path. Inspect result.checks.');
end
if make_plots
    Plot_Project2(result);
end
end

function values = series_values(signal, referenceTime)
% Interpret scalar or vector To Workspace timeseries without using ans.
values = squeeze(signal.Data);
signalTime = signal.Time(:);
if size(values,1) ~= numel(signalTime)
    values = values.';
end
if ~isequal(signalTime,referenceTime)
    values = interp1(signalTime,values,referenceTime,'linear');
end
end
