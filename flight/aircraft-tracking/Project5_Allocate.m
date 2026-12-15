function command = Project5_Allocate(virtual,p)
% Lift-vector inversion followed by limits on the physical actuators.
thrust = virtual(1,:);
verticalLoad = virtual(2,:);
lateralLoad = virtual(3,:);
loadCommand = hypot(verticalLoad,lateralLoad); % positive-lift maneuver
bank = atan2(lateralLoad,verticalLoad);
command = [min(p.thrustMax,max(0,thrust)); ...
           min(p.loadLimits(2),max(p.loadLimits(1),loadCommand)); ...
           min(p.bankLimit,max(-p.bankLimit,bank))];
end
