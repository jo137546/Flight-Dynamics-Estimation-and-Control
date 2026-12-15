function comparison = Project5_CheckSimulink(results)
% Compare the nominal model and four uncertainty corners with the MATLAB run.
% Usage: results = Project5_Main; comparison = Project5_CheckSimulink(results);
if nargin==0
    results = Project5_Main();
end
p = Project5_Parameters();
model = 'Project5_Sim';
load_system(model);
cases = [p.nominal; 0.65,0.05; 0.65,0.12; 1.50,0.05; 1.50,0.12];
peakError = zeros(size(cases,1),3);
for i=1:size(cases,1)
    pair = cases(i,:);
    run = Simulink.SimulationInput(model);
    run = run.setBlockParameter([model '/Plant parameters'],'Value',mat2str(pair.'));
    out = sim(run);
    sig = out.get('stateHistory');
    states = squeeze(sig.Data);
    if size(states,1)~=numel(sig.Time)
        states = states.';
    end
    assert(abs(sig.Time(end)-p.stop)<1e-8,'The Simulink run ended early.');
    col = find(results.metrics.kn==pair(1) & results.metrics.k==pair(2),1);
    expected = squeeze(results.state(:,col,:)).';
    difference = states-interp1(results.time,expected,sig.Time,'linear');
    peakError(i,:) = max(abs(difference),[],1).*[1,180/pi,180/pi];
end
comparison = array2table([cases,peakError],'VariableNames', ...
    {'kn','k','PeakSpeedDifference_mps','PeakPathDifference_deg','PeakHeadingDifference_deg'});
disp(comparison);
assert(all(peakError<1e-3,'all'),'Simulink state histories disagree with the RK4 reference.');
end
