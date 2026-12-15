function [model, changed] = Prepare_Project2_Model(modelFile, saveChanges)
%PREPARE_PROJECT2_MODEL Apply the small Project 2 model repairs in Simulink.
%   MODEL = PREPARE_PROJECT2_MODEL() loads the SLX beside this function and
%   applies only the output dimensions, solver settings, and velocity logs.
%   Existing subsystem connections and block positions are preserved.
%
%   PREPARE_PROJECT2_MODEL(MODELFILE) accepts an SLX path or loaded model name.
%   PREPARE_PROJECT2_MODEL(MODELFILE, true) also saves the repaired model if
%   this function changed it. By default, changes remain in memory so that
%   unrelated edits in an already open model are not saved implicitly.
%
%   The supplied SLX already contains these repairs. This optional function
%   can reapply them through native MATLAB APIs to the baseline model.
%   It does not compile or simulate the model; the runner supplies its
%   physical parameters and initial conditions with SimulationInput.
%
%   MathWorks API references:
%   https://www.mathworks.com/help/simulink/slref/set_param.html
%   https://www.mathworks.com/help/simulink/slref/add_block.html
%   https://www.mathworks.com/help/simulink/slref/add_line.html

if nargin < 1 || isempty(modelFile)
    modelFile = fullfile(fileparts(mfilename('fullpath')), ...
        'Project2_Sim_V2.slx');
end
if nargin < 2
    saveChanges = false;
end
validateattributes(saveChanges, {'logical'}, {'scalar'}, ...
    mfilename, 'saveChanges');

modelHandle = load_system(modelFile);
model = get_param(modelHandle, 'Name');
changed = false;

% Fixed output sizes avoid evaluating these functions with dummy values
% during signal-size inference. Real inputs arrive during simulation.
expressions = {'FT_Quad(u)', 'dynamics(u)', ...
    'Rotational_Kinematic(u)', 'Trans_Kinematic(u)'};
widths = {'6', '6', '3', '3'};
blocks = find_system(model, 'LookUnderMasks', 'all', ...
    'FollowLinks', 'off', 'BlockType', 'MATLABFcn');
matchedBlocks = cell(size(expressions));
for j = 1:numel(expressions)
    matches = false(size(blocks));
    for k = 1:numel(blocks)
        expression = strrep(get_param(blocks{k}, 'MATLABFcn'), ' ', '');
        matches(k) = strcmp(expression, expressions{j});
    end
    if nnz(matches) ~= 1
        error('Project2:FunctionBlockMismatch', ...
            'Expected one block calling %s; found %d.', ...
            expressions{j}, nnz(matches));
    end
    matchedBlocks{j} = blocks{find(matches, 1)};
end

% These paths are unchanged from the baseline model.
dynamicsBlock = [model '/DYNAMICS'];
demuxBlock = [dynamicsBlock '/Demux'];
if ~strcmp(get_param(demuxBlock, 'BlockType'), 'Demux')
    error('Project2:UnexpectedDemux', ...
        'The DYNAMICS/Demux block is not the expected Demux.');
end

for j = 1:numel(matchedBlocks)
    changed = set_if_needed(matchedBlocks{j}, ...
        'OutputDimensions', widths{j}) || changed;
end
changed = set_if_needed(demuxBlock, 'Outputs', '[3;3]') || changed;
changed = set_if_needed(model, ...
    'SolverType', 'Variable-step', 'Solver', 'ode45', ...
    'RelTol', '1e-8', 'AbsTol', '1e-10', 'MaxStep', '0.02', ...
    'ReturnWorkspaceOutputs', 'on') || changed;

% Keep all six logged variables as timeseries. For existing logs, only
% their data format is normalized; their placement and wiring are retained.
existingNames = {'PHI', 'THETA', 'PSI', 'POSITION'};
for j = 1:numel(existingNames)
    logBlocks = find_system(model, 'SearchDepth', 1, ...
        'BlockType', 'ToWorkspace', 'VariableName', existingNames{j});
    if numel(logBlocks) ~= 1
        error('Project2:ExistingLogMismatch', ...
            'Expected one root To Workspace block for %s.', existingNames{j});
    end
    changed = set_if_needed(logBlocks{1}, 'SaveFormat', 'Timeseries', ...
        'MaxDataPoints', 'inf', 'SampleTime', '-1') || changed;
end
changed = ensure_log(model, dynamicsBlock, 1, 'Body velocity', 'UVW', ...
    [1045 680 1120 710]) || changed;
changed = ensure_log(model, dynamicsBlock, 2, 'Body rates', 'PQR', ...
    [1045 735 1120 765]) || changed;

if saveChanges && changed
    save_system(model);
end
end

function changed = set_if_needed(object, varargin)
% Apply changed parameters together; calling this twice is harmless.
updates = {};
for k = 1:2:numel(varargin)
    if ~isequal(get_param(object, varargin{k}), varargin{k + 1})
        updates(end + 1:end + 2) = varargin(k:k + 1); %#ok<AGROW>
    end
end
changed = ~isempty(updates);
if changed
    set_param(object, updates{:});
end
end

function changed = ensure_log(model, sourceBlock, portNumber, ...
    blockName, variableName, position)
% Add a missing logger or reconnect an unconnected one, preserving any
% other existing connection. Never delete or reroute an existing signal.
changed = false;
logBlocks = find_system(model, 'SearchDepth', 1, ...
    'BlockType', 'ToWorkspace', 'VariableName', variableName);
if numel(logBlocks) > 1
    error('Project2:DuplicateLog', ...
        'More than one root To Workspace block logs %s.', variableName);
end
if isempty(logBlocks)
    nameMatches = find_system(model, 'SearchDepth', 1, 'Name', blockName);
    if ~isempty(nameMatches)
        error('Project2:LogNameConflict', ...
            'A different block already uses the name "%s".', blockName);
    end
    logBlock = [model '/' blockName];
    add_block('simulink/Sinks/To Workspace', logBlock, ...
        'VariableName', variableName, 'SaveFormat', 'Timeseries', ...
        'MaxDataPoints', 'inf', 'SampleTime', '-1', ...
        'Position', position);
    changed = true;
else
    logBlock = logBlocks{1};
    changed = set_if_needed(logBlock, 'SaveFormat', 'Timeseries', ...
        'MaxDataPoints', 'inf', 'SampleTime', '-1') || changed;
end

sourcePorts = get_param(sourceBlock, 'PortHandles');
logPorts = get_param(logBlock, 'PortHandles');
lineHandle = get_param(logPorts.Inport(1), 'Line');
if lineHandle == -1
    add_line(model, sourcePorts.Outport(portNumber), ...
        logPorts.Inport(1), 'autorouting', 'on');
    changed = true;
elseif get_param(lineHandle, 'SrcPortHandle') ~= sourcePorts.Outport(portNumber)
    error('Project2:LogConnectionConflict', ...
        ['The %s logger is already connected to a different source. ' ...
         'Its existing connection has been preserved.'], variableName);
end
end
