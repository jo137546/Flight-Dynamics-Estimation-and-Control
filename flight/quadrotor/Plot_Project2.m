function fig = Plot_Project2(result)
%PLOT_PROJECT2 Plot position, velocity, Euler angles and body angular rates.
% Internal angles/rates are radians; only the plotted values become degrees.

t = result.time;
fig = figure('Color','w', 'Name',[result.scenario.title ' - ' result.engine], ...
             'Position',[100 100 1100 700]);

subplot(2,2,1);
plot(t,[result.positionNED(:,1:2),result.altitude],'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Position (m)');
legend('North','East','Altitude','Location','best');
title('Position: altitude = -down');

subplot(2,2,2);
plot(t,result.velocityBody,'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Velocity (m/s)');
legend('u','v','w','Location','best');
title('Velocity in body axes');

subplot(2,2,3);
anglesForPlot = result.eulerRad*180/pi;
anglesForPlot(:,3) = result.yawWrappedRad*180/pi;
plot(t,anglesForPlot,'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Angle (deg)');
legend('\phi (roll)','\theta (pitch)','\psi (yaw)','Location','best');
title('Euler angles: yaw displayed from 0 to 360 deg');

subplot(2,2,4);
plot(t,result.bodyRatesRadps*180/pi,'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Angular rate (deg/s)');
legend('p','q','r','Location','best');
title('Angular velocity in the body frame');

axesHandles = findall(fig,'Type','axes');
set(axesHandles,'FontSize',11);
end
