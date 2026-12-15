function command = Project5_Controller(t,x,p,target,trim)
% Direct sliding surface around a smooth reference. One column per aircraft.
if nargin < 4
    target = p.target;
end
if nargin < 5
    trim = Project5_InitialTrim(p.nominal(1),p.nominal(2),p);
end
guidance = Project5_Guidance(t,target,trim,p);
virtual = Project5_VirtualControl(x,guidance(1:3,:),p,guidance(4:6,:),guidance(7:9,:));
command = Project5_Allocate(virtual,p);
end
