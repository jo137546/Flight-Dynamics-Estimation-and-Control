function modelFile = Build_LQG_Model
% Build the sampled model on first use.
% Delete/rename Project4_LQG.slx yourself to intentionally rebuild it later.
folder = fileparts(mfilename('fullpath'));
model = 'Project4_LQG';
modelFile = fullfile(folder,[model '.slx']);
if isfile(modelFile), return; end
assert(~bdIsLoaded(model), 'Close the unsaved Project4_LQG model before building.');
new_system(model);
cleanup = onCleanup(@() close_system(model,0));
set_param(model,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
    'FixedStep','cfg.Ts','StartTime','0','StopTime','cfg.tf', ...
    'ReturnWorkspaceOutputs','on');
add_block('simulink/Discrete/Discrete State-Space',[model '/CW plant'], ...
    'A','cfg.Ad','B','[cfg.Bd cfg.Gd]','C','eye(6)','D','zeros(6,9)', ...
    'InitialCondition','cfg.s0','SampleTime','cfg.Ts','Position',[850 150 970 220]);
add_block('simulink/Discrete/Discrete State-Space',[model '/Kalman prior'], ...
    'A','cfg.Aest','B','cfg.Best','C','eye(6)','D','zeros(6,6)', ...
    'InitialCondition','cfg.s0','SampleTime','cfg.Ts','Position',[300 450 450 520]);
add_block('simulink/Sources/From Workspace',[model '/Process Gaussian samples'], ...
    'VariableName','LQG_process','Interpolate','off','SampleTime','cfg.Ts', ...
    'Position',[650 300 790 330]);
add_block('simulink/Sources/From Workspace',[model '/Sensor Gaussian samples'], ...
    'VariableName','LQG_measurement','Interpolate','off','SampleTime','cfg.Ts', ...
    'Position',[1040 70 1180 100]);
add_block('simulink/Sources/Constant',[model '/Reference'], ...
    'Value','cfg.target','Position',[220 70 270 100]);
add_block('simulink/Sources/Constant',[model '/Holding acceleration'], ...
    'Value','cfg.uEquilibrium','Position',[380 70 450 100]);
add_block('simulink/Signal Routing/Mux',[model '/Plant inputs'], ...
    'Inputs','2','Position',[815 140 820 240]);
add_block('simulink/Signal Routing/Mux',[model '/Estimator inputs'], ...
    'Inputs','2','Position',[220 450 225 530]);
gain('Position output','cfg.C',[1040 170 1110 200]);
gain('Predicted position','cfg.C',[490 460 560 490]);
gain('Kalman correction','cfg.M',[660 350 730 390]);
gain('LQR feedback','-cfg.K',[380 160 450 200]);
gain('Normalize command','1/cfg.maxAcceleration',[620 250 700 280]);
sumblock('Measured position','++',[1210 160 1230 210]);
sumblock('Innovation','+-',[600 350 620 400]);
sumblock('Current estimate','++',[780 350 800 400]);
sumblock('Tracking error','+-',[310 160 330 210]);
sumblock('Acceleration command','++',[500 160 520 210]);
add_block('simulink/Math Operations/Dot Product',[model '/Command squared norm'], ...
    'Position',[540 250 570 290]);
add_block('simulink/Math Operations/Math Function',[model '/Command norm'], ...
    'Operator','sqrt','Position',[580 250 610 280]);
add_block('simulink/Discontinuities/Saturation',[model '/At least one'], ...
    'LowerLimit','1','UpperLimit','inf','Position',[710 250 760 280]);
add_block('simulink/Math Operations/Product',[model '/Vector thrust limiter'], ...
    'Inputs','*/','Multiplication','Element-wise(.*)', ...
    'Position',[750 160 785 210]);
wire('Vector thrust limiter/1','Plant inputs/1');
wire('Process Gaussian samples/1','Plant inputs/2');
wire('Plant inputs/1','CW plant/1');
wire('CW plant/1','Position output/1');
wire('Position output/1','Measured position/1');
wire('Sensor Gaussian samples/1','Measured position/2');
wire('Vector thrust limiter/1','Estimator inputs/1');
wire('Measured position/1','Estimator inputs/2');
wire('Estimator inputs/1','Kalman prior/1');
wire('Kalman prior/1','Predicted position/1');
wire('Measured position/1','Innovation/1');
wire('Predicted position/1','Innovation/2');
wire('Innovation/1','Kalman correction/1');
wire('Kalman prior/1','Current estimate/1');
wire('Kalman correction/1','Current estimate/2');
wire('Current estimate/1','Tracking error/1');
wire('Reference/1','Tracking error/2');
wire('Tracking error/1','LQR feedback/1');
wire('LQR feedback/1','Acceleration command/1');
wire('Holding acceleration/1','Acceleration command/2');
wire('Acceleration command/1','Vector thrust limiter/1');
wire('Acceleration command/1','Command squared norm/1');
wire('Acceleration command/1','Command squared norm/2');
wire('Command squared norm/1','Command norm/1');
wire('Command norm/1','Normalize command/1');
wire('Normalize command/1','At least one/1');
wire('At least one/1','Vector thrust limiter/2');
sources = {'CW plant','Position output','Vector thrust limiter','Current estimate', ...
    'Measured position','Acceleration command'};
variables = {'x','y','U','xhat','ym','Ucmd'};
for j = 1:numel(sources)
    name = ['Log ' variables{j}];
    add_block('simulink/Sinks/To Workspace',[model '/' name], ...
        'VariableName',variables{j},'SaveFormat','Timeseries', ...
        'MaxDataPoints','inf','Decimation','1','SampleTime','cfg.Ts', ...
        'Position',[1330 60+65*j 1430 90+65*j]);
    wire([sources{j} '/1'],[name '/1']);
end
save_system(model,modelFile);
clear cleanup;
    function gain(name,value,position)
        add_block('simulink/Math Operations/Gain',[model '/' name], ...
            'Gain',value,'Multiplication','Matrix(K*u)','Position',position);
    end
    function sumblock(name,inputs,position)
        add_block('simulink/Math Operations/Sum',[model '/' name], ...
            'Inputs',inputs,'Position',position);
    end
    function wire(source,destination)
        add_line(model,source,destination,'autorouting','on');
    end
end
