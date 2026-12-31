% Runs the original MATLAB files on the inputs of make_inputs.py and prints their results as JSON.
% See README.md. The functions below stand in for files that were already Python when the project
% was put under version control. They follow the Python versions at commit 8a5b7cb.
1;

function [R,V] = MGALT_stateBodies(JD,BOD,CONST,OPT,VAR,planet_parse)
    i = find(BOD.JD == JD);  body = planet_parse(3)/3;
    R = squeeze(BOD.R(i(1),body,:));  V = squeeze(BOD.V(i(1),body,:));
end

function [R,V,pos_rad,pos_ang,vel_rad,vel_tan] = MGALT_conditionsInit(JD,BOD,CONST,OPT,VAR,planet_parse)
    [R,V] = MGALT_stateBodies(JD,BOD,CONST,OPT,VAR,planet_parse);
    r = R/CONST.AU;  v = V*CONST.TU*86400/CONST.AU;
    pos_rad = norm(r);  pos_ang = mod(atan2d(r(2),r(1)),360);
    vel_rad = dot(r,v)/pos_rad;  vel_tan = norm(cross(r,v))/pos_rad;
end

function dY = orbit3D(t,Y,mu)
    dY = [Y(4:6); -mu*Y(1:3)/norm(Y(1:3))^3];
end

function [times,thrust,phi] = DIR_sepVariables(solver,member,index)
    times = member([1,end]);  thrust = member(2:2:end-1);  phi = member(3:2:end-1);
end

function T = getSCThrust(CONST,OPT,pos_rad,mem_thrust)
    direct = strcmp(OPT.solver,'LT_DIR_FSM_2D');
    switch OPT.thrust.thrust_method
        case 'constant'
            T = OPT.thrust.thrust;  if direct && ~mem_thrust, T = 0; end
        case 'variable'
            T = mem_thrust;
        case 'equation'
            T = feval(OPT.thrust.thrust,OPT,pos_rad);  if direct && ~mem_thrust, T = 0; end
    end
    T = T/1000*(CONST.TU*86400)^2/CONST.AU;     % kg*DU/TU^2
end

function d_mass = getSCmdot(CONST,OPT,T)
    if strcmp(OPT.thrust.mdot_method,'equation')
        d_mass = -feval(OPT.thrust.mdot,CONST,T,OPT.thrust.Isp);
    elseif strcmp(OPT.solver,'LT_DIR_FSM_2D') && T == 0
        d_mass = 0;
    else
        d_mass = -OPT.thrust.mdot;
    end
    d_mass = d_mass*CONST.TU*86400;             % kg/TU
end

arguments = argv();
addpath(arguments{1});                          % folder with the original .m files
in = jsondecode(fileread(arguments{2}));
CONST = in.constants;
ode = odeset('RelTol',1e-12,'AbsTol',1e-12);
out = struct();

for i = 1:numel(in.trajectories)
    c = in.trajectories(i);  if iscell(c), c = c{1}; end
    OPT = c.OPT;  OPT.ode = ode;  VAR.transfers = 1;
    [J,plot_vars] = feval(OPT.solver,c.member(:)',c.BOD,CONST,OPT,VAR);
    % The states before the target is chosen, and the target as the solver gets it
    path = plot_vars.transfers{1,1};
    [~,~,r,a,u,v] = MGALT_conditionsFinal(plot_vars.JD,c.BOD,CONST,OPT,VAR,[4:6],mod(path(end,end-3),360));
    wide = CONST;  wide.Mars_SOI = 2*in.soi_factor*in.soi_radius;  % SOIIntersectLocation halves it
    [crosses,~,values] = SOIIntersectCheck(c.BOD,wide,OPT,VAR,plot_vars,2);
    out.trajectories{i} = struct('cost',J,'end_state',path(end,end-4:end), ...
        'lowest_radius',min(path(:,end-4)),'target',[r,a,u,v], ...
        'crosses_soi',crosses,'crossing',values);
end

for i = 1:numel(in.crossings)
    c = in.crossings(i);
    CONST.Mars_SOI = 2*c.radius*CONST.AU;       % SOIIntersectLocation halves it
    [crosses,values] = SOIIntersectLocation(struct('bodies',{{'Earth','Mars'}}),CONST,c.center*CONST.AU, ...
        c.position,c.velocity,2);
    out.crossings{i} = struct('crosses',crosses,'values',values);
end

OPT = struct();  OPT.thrust.Isp = in.isp;
for i = 1:numel(in.radii)
    T = SolarSail_thrust(OPT,in.radii(i));      % N
    out.thrust(i) = T;
    out.mass_flow(i) = SolarSail_mdot(CONST,T/1000*(CONST.TU*86400)^2/CONST.AU,in.isp);
end
disp(jsonencode(out,'ConvertInfAndNaN',true));
