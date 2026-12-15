function Plot_LQG_Results(logs,cfg,metrics,folder)
% Required report plots plus estimation/noise evidence. No report PDF created.
if ~isfolder(folder), mkdir(folder); end
t = logs.time;
colours = lines(3);
fig = figure('Name','LQG position velocity and force','Color','w');
layout = tiledlayout(fig,3,1,'TileSpacing','compact');
ax = nexttile(layout); hold(ax,'on');
for j=1:3
    plot(ax,t,logs.state(:,j),'Color',colours(j,:),'LineWidth',1);
    yline(ax,cfg.target(j),'--','Color',colours(j,:),'HandleVisibility','off');
    yline(ax,cfg.target(j)+cfg.positionTolerance(j),':','Color',colours(j,:),'HandleVisibility','off');
    yline(ax,cfg.target(j)-cfg.positionTolerance(j),':','Color',colours(j,:),'HandleVisibility','off');
end
legend(ax,{'x','y','z'},'Location','best'); ylabel(ax,'Position (m)'); grid(ax,'on');
title(ax,'True LVLH position with reference and configured tolerance bands');
ax = nexttile(layout); plot(ax,t,logs.state(:,4:6),'LineWidth',1);
legend(ax,{'v_x','v_y','v_z'},'Location','best'); ylabel(ax,'Velocity (m/s)'); grid(ax,'on');
ax = nexttile(layout); plot(ax,t,vecnorm(logs.force,2,2),'LineWidth',1); hold(ax,'on');
yline(ax,cfg.forceLimit,'r--',sprintf('%.3g N limit',cfg.forceLimit)); ylabel(ax,'Applied thrust norm (N)');
xlabel(ax,'Time (s)'); grid(ax,'on');
set(findall(fig,'Type','axes'),'FontSize',11);
exportgraphics(fig,fullfile(folder,'Position_Velocity_Force.png'),'Resolution',200);
fig = figure('Name','Follower relative trajectory','Color','w');
ax = axes(fig); plot3(ax,logs.state(:,1),logs.state(:,2),logs.state(:,3),'LineWidth',1);
hold(ax,'on'); scatter3(ax,cfg.s0(1),cfg.s0(2),cfg.s0(3),60,'g','filled');
scatter3(ax,cfg.target(1),cfg.target(2),cfg.target(3),80,'r','filled');
xlabel(ax,'Radial x (m)'); ylabel(ax,'Along-track y (m)'); zlabel(ax,'Normal z (m)');
legend(ax,{'Follower','Initial','Target'},'Location','best');
grid(ax,'on'); axis(ax,'equal'); view(ax,3); set(ax,'FontSize',11);
title(ax,'Follower trajectory in the leader LVLH frame');
exportgraphics(fig,fullfile(folder,'LVLH_Trajectory.png'),'Resolution',200);
fig = figure('Name','Kalman estimation','Color','w');
layout = tiledlayout(fig,2,1,'TileSpacing','compact');
ax = nexttile(layout); plot(ax,t,logs.measurement-logs.output,':'); hold(ax,'on');
plot(ax,t,logs.estimate(:,1:3)-logs.state(:,1:3),'LineWidth',1);
xlabel(ax,'Time (s)'); ylabel(ax,'Position error (m)'); grid(ax,'on');
title(ax,'Dotted sensor errors and solid Kalman position errors');
legend(ax,{'sensor x','sensor y','sensor z','KF x','KF y','KF z'},'Location','best');
ax = nexttile(layout); plot(ax,t,logs.estimate(:,4:6)-logs.state(:,4:6),'LineWidth',1);
xlabel(ax,'Time (s)'); ylabel(ax,'Velocity estimate error (m/s)'); grid(ax,'on');
legend(ax,{'v_x','v_y','v_z'},'Location','best');
set(findall(fig,'Type','axes'),'FontSize',11);
exportgraphics(fig,fullfile(folder,'Kalman_Errors.png'),'Resolution',200);
fig = figure('Name','Steady tracking errors','Color','w');
layout = tiledlayout(fig,3,1,'TileSpacing','compact');
names = {'x','y','z'};
for j=1:3
    ax = nexttile(layout); plot(ax,t,logs.state(:,j)-cfg.target(j),'LineWidth',1); hold(ax,'on');
    yline(ax,cfg.positionTolerance(j),'r:'); yline(ax,-cfg.positionTolerance(j),'r:');
    xlim(ax,[metrics.windowStart metrics.windowEnd]); grid(ax,'on');
    ylabel(ax,[names{j} ' error (m)']);
end
xlabel(ax,'Time (s)'); set(findall(fig,'Type','axes'),'FontSize',11);
exportgraphics(fig,fullfile(folder,'Steady_Tracking_Errors.png'),'Resolution',200);
end
