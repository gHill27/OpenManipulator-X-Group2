%% Task 1: Inverse Dynamics Control
clc, clear all, close all;

%% Paths
addpath("Identification");
addpath("Communication_Code");
addpath("generated_dynamics");
addpath("Proj2Bonuses");
    
%% Load rigid body tree
robot = createRigidBodyTree;
robot.DataFormat = "column";
robot.Gravity = [0; 0; -9.81];

%% Controller setup
eeName = "end_effector";

%% The URDF has 6 movable joints: 4 arm joints + 2 gripper joints.
qFull = homeConfiguration(robot);
qFull(:) = 0;

%% The Joints we can control for position control
armJointIdx = 1:4;

%% Geometric parameters
params.a0 = 0.012;
params.d1 = 0.0595;
params.a1 = 0.024;
params.d2 = 0.128;
params.a2 = 0.124;
params.le = 0.12;

%% Timing
t_sample = 0.01;
tfin = 10;
t = 0:t_sample:tfin;
N = length(t);


%% State variables
q = zeros(4, N+1);
qdot = zeros(4, N+1);
q_err = zeros(4, N+1);
tau_k = zeros(4, N);
dt = zeros(1, N);
scenario = 1;

%% System parameters
R =load('Identification/identification_result.mat');
p = [R.p(1:6); ...
     R.x_opt_vec(1); R.x_opt_vec(2); R.x_opt_vec(3); R.x_opt_vec(4); ...
     R.x_opt_vec(5); R.x_opt_vec(6); R.x_opt_vec(7); ...
     R.x_opt_vec(8); R.x_opt_vec(9); R.x_opt_vec(10); ...
     R.x_opt_vec(11); R.x_opt_vec(12); R.x_opt_vec(13); ...
     R.x_opt_vec(14); R.x_opt_vec(15); R.x_opt_vec(16); ...
     R.id_info.g];
pf = [R.x_opt_vec(17); R.x_opt_vec(18); R.x_opt_vec(19); R.x_opt_vec(20)];

qFull(armJointIdx) = q(:,1);
show(robot, qFull, "PreservePlot", false, "Frames", "off", "FastUpdate", true);
axis([-0.1 0.4 -0.3 0.3 0 0.4]);
drawnow limitrate;

%% Desired states for each joint
q(:, 1) = [0.5, -0.35, 0.30, 0.15]';

% q_des = [0.5, -0.35, 0.30, 0.15]';
% qdot_des = [0, 0, 0, 0]';
% qdotdot_des = [0, 0, 0, 0]';

pdot_c = [0;0;0];
p_c = [0.212; 0.109; 0.182];
x_des = zeros(4, N);
xdot_des = zeros(4, N);
xdotdot_des = zeros(4, N);
x = zeros(4,N+1);
x(:, 1) = [FK_fun(q(:, 1), R.p(1:6)); q(2, 1) + q(3, 1) + q(4, 1)];
xdot = zeros(4,N+1);

x_err = zeros(4, N);
det_Ja = zeros(1, N);


Kp_work = diag([1600, 1600, 3000, 3000]);
Kd_work = diag([80, 80, 120, 120]);

%% Desired Admittance Params:
Md = diag([1,1,1]);
Dd = diag([20,20,20]);
Kd = diag([100,100,100]);
% Kd = diag([0,0,0]);


Ja = openManipulatorJacobian_a(q(:,1),R.p(1:6));

%% Main simulation loop
p_c_log  = zeros(3, N);                                
Fext_log = zeros(3, N);                                
for k = 1:N
    if scenario == 1 
        if t(k) >= 2 && t(k) < 6
            Fext = [0;0;-2];
        else
            Fext = [0;0;0];
        end
    else 
        if x(2,k) > 0.03
            Fext = [0; -1000*(x(2,k)-0.03); 0];
        else
            Fext = [0;0;0];
        end
    end
    
    tic
    % desired pose for scenario A
    if scenario == 1
        x_des(:, k) = [0.212; 0.109; 0.182; 0.1];
        xdot_des(:, k) = [0; 0; 0; 0];
        xdotdot_des(:, k) = [0; 0; 0; 0];
    else
        % Desired pose for scenario B
        x_des(:, k) = [0.20 + 0.05*cos(2*pi*t(k)/5); 0.05*sin(2*pi*t(k)/5); 0.1; pi/4];
        xdot_des(:, k) = [-0.02*pi*sin(2*pi*t(k)/5); 0.02*pi*cos(2*pi*t(k)/5); 0; 0];
        xdotdot_des(:, k) = [-0.008*pi^2*cos(2*pi*t(k)/5); -0.008*pi^2*sin(2*pi*t(k)/5); 0; 0];
    end
    phi_d = x_des(4,k);
    
    % control action at current state your controller should be here
    [pdot_c,p_c] = admittance_controller(t_sample, Kd, Dd, Md, x_des(:,k), pdot_c, p_c, Fext);
    p_c_log(:, k)  = p_c;                                  
    Fext_log(:, k) = Fext;                                 
    x_c = [p_c; phi_d];
    xdot_c = [pdot_c; 0];
    xdotdot_c = [0;0;0;0];
    tau_k(:,k) = workspace_controller(q(:,k),qdot(:,k),x(:,k),xdot(:,k),x_c,xdot_c,xdotdot_c,Kp_work,Kd_work,R.p(1:6),[Fext;0]);
    

    while toc < t_sample
    end

    dt(k) = toc;

    % RK4 integration on x = [q; q_dot]
    h  = t_sample / 10;
    xk = [q(:,k); qdot(:,k)];
    
    % This model is just an approximation of the system.
    for s = 1:10
        f = @(xs) [ ...
            xs(5:8); ...
            M_fun(xs(1:4), p) \ (tau_k(:, k) ...
                + openManipulatorJacobian_a(xs(1:4), R.p(1:6))' * [Fext; 0] ... % <--- FIXED
                - C_fun(xs(1:4), xs(5:8), p) * xs(5:8) ...
                - G_fun(xs(1:4), p) ...
                - ViscousFriction_fun(xs(5:8), pf)) ...
        ];
        k1 = f(xk);
        k2 = f(xk + 0.5*h*k1);
        k3 = f(xk + 0.5*h*k2);
        k4 = f(xk + h*k3);
        xk = xk + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    end
    x_next = xk;

    % Update the states of the system
    q(:,k+1) = x_next(1:4);
    qdot(:,k+1) = x_next(5:8);
    Ja = openManipulatorJacobian_a(q(:,k+1),R.p(1:6)) ;
    x(:, k+1) = [FK_fun(q(:, k+1), p); q(2, k+1) + q(3, k+1) + q(4, k+1)]; % adds phi
    xdot(:,k+1) = Ja*qdot(:,k+1);    
    x_err(:, k) = x_des(:,k) - x(:, k);
    det_Ja(k) = det(Ja);

    
    %% Update joints
    % qFull(armJointIdx) = q(:,k+1);
    % show(robot, qFull, "PreservePlot", false, "Frames", "off");
    % axis([-0.1 0.4 -0.3 0.3 0 0.4]);
    % grid on;
    % drawnow;

    if mod(k, 5) == 0
        qFull(armJointIdx) = q(:,k+1);
        show(robot, qFull, "PreservePlot", false, "Frames", "off", "FastUpdate", true);
        axis([-0.1 0.4 -0.3 0.3 0 0.4]);
        drawnow limitrate;
    end

end

%% --- Bonus Task 2 Metrics & Plotting Results (Tabbed Window) ---
colors = lines(4);

if scenario == 1
    scen_label = 'Scenario A';
    idx_ss = (t >= 5.0) & (t < 6.0);
    p_tilde_ss = mean(x(1:3, idx_ss) - x_des(1:3, idx_ss), 2);
    fprintf('Scenario A steady-state deviation p_tilde [m]: [%.5f, %.5f, %.5f]\n', p_tilde_ss);
else
    scen_label = 'Scenario B';
    max_pen    = max(0, max(x(2, 1:N) - 0.03));
    peak_fy    = min(Fext_log(2, :));
    idx_free   = (t >= 7.5) & (t <= 10.0);
    rmse_free  = sqrt(mean(sum((x_des(1:3, idx_free) - x(1:3, idx_free)).^2, 1)));
    fprintf('Scenario B max wall penetration: %.3f mm\n', max_pen * 1e3);
    fprintf('Scenario B peak contact force f_y: %.4f N\n', peak_fy);
    fprintf('Scenario B free-space position RMSE (7.5-10 s): %.3f mm\n', rmse_free * 1e3);
end

fig = figure('Name', sprintf('Bonus 2: Admittance Control (%s)', scen_label), 'Color', 'w');
tg  = uitabgroup(fig);

% 1. Each component of p_d(t), p_c(t), and p(t) — one plot per axis
axis_names = {'x', 'y', 'z'};
for i = 1:3
    ax = axes(uitab(tg, 'Title', sprintf('Position p_%s', axis_names{i}), 'BackgroundColor', 'w'));
    hold(ax, 'on');
    plot(ax, t, x_des(i, :),   '--k', 'LineWidth', 1.5);
    plot(ax, t, p_c_log(i, :), 'b-',  'LineWidth', 1.5);
    plot(ax, t, x(i, 1:N),     'r:',  'LineWidth', 1.8);
    hold(ax, 'off');
    title(ax, sprintf('End-Effector Position p_%s(t) (%s)', axis_names{i}, scen_label));
    xlabel(ax, 'Time [s]');
    ylabel(ax, sprintf('p_%s [m]', axis_names{i}));
    legend(ax, 'p_d', 'p_c', 'p', 'Location', 'best');
    grid(ax, 'on');
end

% 2. External force components f_ext(t)
ax_f = axes(uitab(tg, 'Title', 'External Force', 'BackgroundColor', 'w'));
hold(ax_f, 'on');
for i = 1:3
    plot(ax_f, t, Fext_log(i, :), 'Color', colors(i, :), 'LineWidth', 1.5);
end
hold(ax_f, 'off');
title(ax_f, sprintf('External Force f_{ext}(t) (%s)', scen_label));
xlabel(ax_f, 'Time [s]');
ylabel(ax_f, 'Force [N]');
legend(ax_f, 'f_{ext,x}', 'f_{ext,y}', 'f_{ext,z}', 'Location', 'best');
grid(ax_f, 'on');

% 3. Pitch angle phi(t) together with phi_d(t)
ax_phi = axes(uitab(tg, 'Title', 'Pitch Angle', 'BackgroundColor', 'w'));
hold(ax_phi, 'on');
plot(ax_phi, t, x_des(4, :), '--k', 'LineWidth', 1.5);
plot(ax_phi, t, x(4, 1:N),   'b-',  'LineWidth', 1.5);
hold(ax_phi, 'off');
title(ax_phi, sprintf('Gripper Pitch \\phi(t) vs. \\phi_d(t) (%s)', scen_label));
xlabel(ax_phi, 'Time [s]');
ylabel(ax_phi, 'Pitch [rad]');
legend(ax_phi, '\phi_d', '\phi', 'Location', 'best');
grid(ax_phi, 'on');

% 4. Control torques tau_i(t)
ax_tau = axes(uitab(tg, 'Title', 'Control Torques', 'BackgroundColor', 'w'));
hold(ax_tau, 'on');
for i = 1:4
    plot(ax_tau, t, tau_k(i, :), 'Color', colors(i, :), 'LineWidth', 1.5);
end
hold(ax_tau, 'off');
title(ax_tau, sprintf('Control Torques \\tau_i(t) (%s)', scen_label));
xlabel(ax_tau, 'Time [s]');
ylabel(ax_tau, 'Torque [N\cdot m]');
legend(ax_tau, '\tau_1', '\tau_2', '\tau_3', '\tau_4', 'Location', 'best');
grid(ax_tau, 'on');

% 5. Scenario B only: x-y path with desired circle, wall, and max penetration
if scenario ~= 1
    ax_xy = axes(uitab(tg, 'Title', 'X-Y Path & Wall', 'BackgroundColor', 'w'));
    hold(ax_xy, 'on');
    % Shaded wall region (p_y > 0.03 m)
    patch(ax_xy, [0.13 0.27 0.27 0.13], [0.03 0.03 0.065 0.065], ...
        [0.88 0.88 0.88], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    yline(ax_xy, 0.03, 'r-', 'LineWidth', 2);
    plot(ax_xy, x_des(1, :), x_des(2, :), '--k', 'LineWidth', 1.5);
    plot(ax_xy, x(1, 1:N),   x(2, 1:N),   'b-',  'LineWidth', 1.5);
    hold(ax_xy, 'off');
    axis(ax_xy, 'equal');
    xlim(ax_xy, [0.13 0.27]);
    ylim(ax_xy, [-0.065 0.065]);
    title(ax_xy, sprintf('X-Y Path vs. Wall (Max Penetration = %.2f mm)', max_pen * 1e3));
    xlabel(ax_xy, 'p_x [m]');
    ylabel(ax_xy, 'p_y [m]');
    legend(ax_xy, 'Wall (p_y = 0.03 m)', 'Desired Circle', 'Actual Path', 'Location', 'best');
    grid(ax_xy, 'on');
end