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
x = zeros(4,N+1);
xdot = zeros(4,N+1);
tau_k = zeros(4, N);
dt = zeros(1, N);
x_des_hist = zeros(4, N);
x_err = zeros(4, N);
det_Ja = zeros(1, N);

%% Desired states for each joint
q(:, 1) = [0, 0, 0, pi/4]';
qdot(:,1) = [0,0,0,0]';

% qdot_des = [0, 0, 0, 0]';
% qdotdot_des = [0, 0, 0, 0]';

% Kp = diag([1200, 1200, 1200, 1200]);
% Kd = diag([40, 40, 40, 40]);
Kp = diag([1600, 1600, 3000, 3000]);
Kd = diag([80, 80, 120, 120]);
% q_err(:, 1) = q_des - q(:, 1);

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

x(:, 1) = [FK_fun(q(:, 1), p); q(2, 1) + q(3, 1) + q(4, 1)];


qFull(armJointIdx) = q(:,1);
show(robot, qFull, "PreservePlot", false, "Frames", "off", "FastUpdate", true);
axis([-0.1 0.4 -0.3 0.3 0 0.4]);
drawnow limitrate;

M_til_fun(q(:,1))
C_til_fun(q(:,1), qdot(:,1))
G_til_fun(q(:,1))

%% Main simulation loop
for k = 1:N
    tic

    x_des = [0.20 + 0.05*cos(2*pi*t(k)/5); 0.05*sin(2*pi*t(k)/5); 0.1; pi/4];
    xdot_des = [-0.02*pi*sin(2*pi*t(k)/5); 0.02*pi*cos(2*pi*t(k)/5); 0; 0];
    xdotdot_des = [-0.008*pi^2*cos(2*pi*t(k)/5); -0.008*pi^2*sin(2*pi*t(k)/5); 0; 0];

    Ja = (openManipulatorJacobian_a(q(:, k), R.p(1:6)));
    % control action at current state your controller should be here
    tau_k(:, k) = workspace_controller(q(:,k), qdot(:,k), x(:,k), xdot(:,k), x_des, xdot_des,xdotdot_des, Kp, Kd, Ja, p);

    while toc < t_sample
    end

    dt(k) = toc;

    % RK4 integration on x = [q; q_dot]
    h = dt(k);

    xk = [q(:,k); qdot(:,k)];
    
    % This model is just an approximation of the system.
    % Feel free to modify the model based on the system
    f = @(x) [ ...
        x(5:8); ...
        M_fun(x(1:4), p) \ (tau_k(:,k) ...
        - C_fun(x(1:4), x(5:8), p) * x(5:8) ...
        - G_fun(x(1:4), p) ...
        - ViscousFriction_fun(x(5:8), pf)) ...
    ];
    % Runge Kutta
    k1 = f(xk);
    k2 = f(xk + 0.5*h*k1);
    k3 = f(xk + 0.5*h*k2);
    k4 = f(xk + h*k3);

    x_next = xk + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    % Update the states of the system
    q(:,k+1) = x_next(1:4);
    qdot(:,k+1) = x_next(5:8);
    x(:, k+1) = [FK_fun(q(:, k+1), p); q(2, k+1) + q(3, k+1) + q(4, k+1)];
    xdot(:,k+1) = Ja*qdot(:,k+1);

    x_des_hist(:, k) = x_des;
    x_err(:, k) = x_des - x(:, k);
    det_Ja(k) = det(Ja);

    %q_err(:, k+1) = q_des - q(:, k+1);

    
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

q(:, k)

%% --- Plotting Results ---
colors = lines(4);

% 1. Workspace coordinates x_i(t) and desired values x_d,i(t)
figure('Name', 'Workspace Coordinates', 'Color', 'w');
labels_x = {'x [m]', 'y [m]', 'z [m]', '\theta [rad]'};
for i = 1:4
    subplot(4, 1, i);
    hold on;
    plot(t, x(i, 1:N), 'Color', colors(i,:), 'LineWidth', 1.5);
    plot(t, x_des_hist(i, :), '--k', 'LineWidth', 1.2);
    hold off;
    ylabel(labels_x{i});
    legend('Actual', 'Desired', 'Location', 'best');
    grid on;
end
xlabel('Time [s]');
sgtitle('Workspace Coordinates x_i(t) vs. Desired x_{d,i}(t)');

% 2. End-effector path in the x-y plane with desired circle
figure('Name', 'XY Path', 'Color', 'w');
hold on;
plot(x_des_hist(1, :), x_des_hist(2, :), '--k', 'LineWidth', 1.5);
plot(x(1, 1:N), x(2, 1:N), 'b', 'LineWidth', 1.5);
hold off;
axis equal;
xlabel('x [m]');
ylabel('y [m]');
title('End-Effector Path in the x-y Plane');
legend('Desired Circle', 'Actual Path', 'Location', 'best');
grid on;

% 3. Tracking error components e_i(t) and RMSE over 5 <= t <= 10 s
idx_rev2 = (t >= 5) & (t <= 10);
pos_err_norm = vecnorm(x_err(1:3, idx_rev2), 2, 1);
rmse_pos = sqrt(mean(pos_err_norm.^2));
fprintf('Position RMSE (5 <= t <= 10 s): %.6f m (%.3f mm)\n', rmse_pos, rmse_pos*1000);

figure('Name', 'Tracking Error', 'Color', 'w');
hold on;
for i = 1:4
    plot(t, x_err(i, :), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title(sprintf('Tracking Error e_i(t) (Position RMSE_{5-10s} = %.4f mm)', rmse_pos*1000));
xlabel('Time [s]');
ylabel('Error [m / rad]');
legend('e_x', 'e_y', 'e_z', 'e_\theta', 'Location', 'best');
grid on;

% 4. Joint positions q_i(t) and control torques tau_i(t)
figure('Name', 'Joint Positions and Torques', 'Color', 'w');
subplot(2, 1, 1);
hold on;
for i = 1:4
    plot(t, q(i, 1:N), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Joint Positions q_i(t)');
ylabel('Position [rad]');
legend('q_1', 'q_2', 'q_3', 'q_4', 'Location', 'best');
grid on;

subplot(2, 1, 2);
hold on;
for i = 1:4
    plot(t, tau_k(i, :), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Control Torques \tau_i(t)');
xlabel('Time [s]');
ylabel('Torque [N\cdot m]');
legend('\tau_1', '\tau_2', '\tau_3', '\tau_4', 'Location', 'best');
grid on;

% 5. det(J_a(q(t)))
figure('Name', 'Jacobian Determinant', 'Color', 'w');
plot(t, det_Ja, 'LineWidth', 1.5);
yline(0, '--r', 'Singularity');
title('Analytical Jacobian Determinant det(J_a(q(t)))');
xlabel('Time [s]');
ylabel('det(J_a)');
grid on;