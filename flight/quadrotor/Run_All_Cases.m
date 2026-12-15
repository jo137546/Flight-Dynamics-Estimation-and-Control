function results = Run_All_Cases(engine)
%RUN_ALL_CASES Run all required motions and export plots and MATLAB data.
% results = Run_All_Cases;           % Simulink
% results = Run_All_Cases('matlab'); % Base MATLAB ode45
% Outputs are generated in a results_<engine> folder beside this function.

if nargin < 1, engine = 'simulink'; end
engine = lower(strtrim(char(engine)));
assert(any(strcmp(engine,{'simulink','matlab'})), ...
    'Project2:UnknownEngine','Choose ''simulink'' or ''matlab''.');
previousFolder = pwd;
restoreFolder = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
cd(fileparts(mfilename('fullpath')));
Check_Project2;
names = {'hover','spin','sluf'};
results = cell(1,3);
outputFolder = fullfile(fileparts(mfilename('fullpath')),['results_' engine]);
if ~exist(outputFolder,'dir'), mkdir(outputFolder); end

for j = 1:3
    results{j} = Run_Quadrotor_Case(names{j},engine,false);
    assert(results{j}.checks.passed,'Project2:ExportCheckFailed', ...
        'The %s run failed its trim checks; inspect it before exporting.', names{j});
    fig = Plot_Project2(results{j});
    set(fig,'PaperPositionMode','auto');
    print(fig,fullfile(outputFolder,[names{j} '.png']),'-dpng','-r180');
end
save(fullfile(outputFolder,'Project2_results.mat'),'results');

% A compact comparison for the report; detailed velocity/rate plots above.
overview = figure('Color','w','Name',['All three cases - ' engine], ...
                  'Position',[80 80 1200 850]);
for j = 1:3
    R = results{j};
    subplot(3,3,j);
    plot(R.time,R.positionNED(:,1),'LineWidth',1.5); grid on;
    ylabel('North (m)'); title(R.scenario.title);
    subplot(3,3,3+j);
    plot(R.time,R.altitude,'LineWidth',1.5); grid on;
    ylabel('Altitude (m)'); ylim([R.parameters.altitude-1,R.parameters.altitude+1]);
    subplot(3,3,6+j);
    plot(R.time,R.yawWrappedRad*180/pi,'LineWidth',1.5); grid on;
    ylabel('Heading (deg)'); xlabel('Time (s)');
end
set(findall(overview,'Type','axes'),'FontSize',10);
set(overview,'PaperPositionMode','auto');
print(overview,fullfile(outputFolder,'all_cases.png'),'-dpng','-r180');
fprintf('\nPlots and data saved in:\n%s\n',outputFolder);
end
