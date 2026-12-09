%% Task 1: Inverse Dynamics Control
clc, clear all, close all;

%% Paths
addpath("Identification");
addpath("Communication_Code");
addpath("generated_dynamics");
run_tag = 'IDC_sim';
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
current = zeros(4, N);
dt = zeros(1, N);

%% Desired states for each joint
q(:, 1) = [0.1, 0.1, 0.1, 0]';

q_des = [0.5, -0.35, 0.30, 0.15]';
qdot_des = [0, 0, 0, 0]';
qdotdot_des = [0, 0, 0, 0]';

%Kp = diag([100, 100, 200, 400]);
%Kd = diag([25, 25, 50, 100]);


Kp = diag([80, 100, 300, 400]);
Kd = diag([18, 25, 65, 85]);

q_err(:, 1) = q_des - q(:, 1);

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

%% Main simulation loop
for k = 1:N
    tic

    % control action at current state your controller should be here
    tau_k(:, k) = inverse_controller(q_des, q(:,k), qdot_des, qdot(:,k), qdotdot_des, Kp, Kd, p, pf);
    current(:, k) = torque_to_current(tau_k(:,k));
    while toc < t_sample
    end

    dt(k) = toc;

    % RK4 integration on x = [q; q_dot]
    h = t_sample;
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

    q_err(:, k+1) = q_des - q(:, k+1);

    
    %% Update joints
    if mod(k, 5) == 0
        qFull(armJointIdx) = q(:,k+1);
        show(robot, qFull, "PreservePlot", false, "Frames", "off", "FastUpdate", true);
        axis([-0.1 0.4 -0.3 0.3 0 0.4]);
        drawnow limitrate;
    end
end

q(:, k)

%% --- Plotting Results (Separate Figures) ---

% Create an extended time vector for the states (size N+1 to match q, qdot, q_err)
t_ext = [t, t(end) + t_sample];

%% --- RMSE, Final Error & Save to Single .mat File ---                     % <--- ADDED
rmse      = sqrt(mean(q_err.^2, 2));                                        % <--- ADDED
final_err = q_err(:, end);                                                  % <--- ADDED
fprintf('\n=== %s Results ===\n', run_tag);                                 % <--- ADDED
disp(table((1:4)', rmse, final_err, ...                                     % <--- ADDED
    'VariableNames', {'Joint', 'RMSE_rad', 'FinalErr_rad'}));               % <--- ADDED

data_dir = fullfile(pwd, 'data');                                           % <--- ADDED
if ~exist(data_dir, 'dir'), mkdir(data_dir); end                            % <--- ADDED
mat_file = fullfile(data_dir, 'experiment_data.mat');                       % <--- ADDED

% Pack existing variables under this run's name                             % <--- ADDED
S.(run_tag) = struct('t', t, 't_ext', t_ext, 'dt', dt, ...                  % <--- ADDED
                     'q', q, 'qdot', qdot, 'current', current, ...          % <--- ADDED
                     'tau_k', tau_k, 'q_err', q_err, 'q_des', q_des, ...    % <--- ADDED
                     'rmse', rmse, 'final_err', final_err);                 % <--- ADDED
if isfile(mat_file)                                                         % <--- ADDED
    save(mat_file, '-struct', 'S', '-append'); % Adds/updates only run_tag  % <--- ADDED
else                                                                        % <--- ADDED
    save(mat_file, '-struct', 'S');                                         % <--- ADDED
end                                                                         % <--- ADDED

colors = lines(4); % Generate 4 distinct colors for the joints

% 1. Joint positions qi(t) and desired values qd,i
figure('Name', 'Joint Positions', 'Color', 'w');
hold on;
for i = 1:4
    plot(t_ext, q(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
end
% Plot desired positions as dashed lines
for i = 1:4
    plot([t_ext(1), t_ext(end)], [q_des(i), q_des(i)], '--', 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Joint Positions q_i(t)');
xlabel('Time [s]');
ylabel('Position [rad]');
legend('q_1', 'q_2', 'q_3', 'q_4', 'q_{d,1}', 'q_{d,2}', 'q_{d,3}', 'q_{d,4}', 'Location', 'best');
grid on;

% 2. Joint velocities qdot_i(t)
figure('Name', 'Joint Velocities', 'Color', 'w');
hold on;
for i = 1:4
    plot(t_ext, qdot(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Joint Velocities dq_i(t)/dt');
xlabel('Time [s]');
ylabel('Velocity [rad/s]');
legend('dq_1', 'dq_2', 'dq_3', 'dq_4', 'Location', 'best');
grid on;

% 3. Tracking error components ei(t)
figure('Name', 'Tracking Error', 'Color', 'w');
hold on;
for i = 1:4
    plot(t_ext, q_err(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Tracking Error e_i(t)');
xlabel('Time [s]');
ylabel('Error [rad]');
legend('e_1', 'e_2', 'e_3', 'e_4', 'Location', 'best');
grid on;

% 4. Control torques tau_i(t)
figure('Name', 'Control Torques', 'Color', 'w');
hold on;
% tau_k and t are size N, so they match without extending
for i = 1:4
    plot(t, tau_k(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Control Torques \tau_i(t)');
xlabel('Time [s]');
ylabel('Torque [N\cdot m]');
legend('\tau_1', '\tau_2', '\tau_3', '\tau_4', 'Location', 'best');
grid on;

% 5. Joint RMSE bar chart
figure('Name', 'Joint RMSE', 'Color', 'w');
b = bar(1:4, rmse, 'FaceColor', 'flat');
b.CData = colors;
text(b.XEndPoints, b.YEndPoints, compose('%.4f', rmse), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
title(sprintf('Joint Tracking RMSE (%s)', strrep(run_tag, '_', ' ')));
xlabel('Joint');
ylabel('RMSE [rad]');
xticks(1:4);
xticklabels({'Joint 1', 'Joint 2', 'Joint 3', 'Joint 4'});
grid on;