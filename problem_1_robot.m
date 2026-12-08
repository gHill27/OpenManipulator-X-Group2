%% Setup robot
clc, clear all, close all;

%% Add Subfolder
addpath("Communication_Code");
addpath("generated_dynamics")

%% Define robot
robot = Robot();

robot.writeTime(2.0)
robot.writeMode('p') %sets it to position command.
%robot.writeJoints(rad2deg([0,0,0,0]))
robot.writeJoints(rad2deg([0.1,0.1,0.1,0])); %go home
pause(2.0)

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

%% Define sample time
t_sample = 0.02;
tfin = 10;
t = 0:t_sample:tfin;

%% Factor from degres to rad
factor_mA_to_A = 1/1000;
factor_A_to_mA = 1000/1;

%% Joint Positions
q_real = zeros(4, length(t)+1);
q_dot_real = zeros(4, length(t)+1);
current_real = zeros(4, length(t)+1);
tau_k = zeros(4, length(t));
dt = zeros(1,length(t));
t_log = zeros(1, length(t)+1);


%% Read Initial Conditions
joint_readings = robot.getJointsReadings();
q_real(:, 1) = deg2rad(joint_readings(1, :));
q_dot_real(:, 1) = deg2rad(joint_readings(2, :));
current_real(:, 1) = joint_readings(3, :)*factor_mA_to_A;

%% Constants
q_des = [0.5, -0.35, 0.30, 0.15]';
qdot_des = [0, 0, 0, 0]';
qdotdot_des = [0, 0, 0, 0]';

% Kp = diag([100, 100, 200, 400]);
% Kd = diag([25, 25, 50, 100]);

%Kp = diag([80, 100, 300, 400]);
%Kd = diag([18, 25, 65, 85]);

% last gains
Kp = diag([100, 150, 300, 400]);   % unchanged
Kd = diag([20, 25, 40, 35]);       % unchanged
Ki = diag([0.05, 0.5, 0.5, 0.7]);

tau_i_max = [0.02; 0.12; 0.10; 0.03];      % about the measured residuals, no extra margin
e_max     = tau_i_max ./ diag(Ki);
e_int     = zeros(4,1);
e_prev    = q_des - q_real(:,1);           % before the loop

%% Define the type of low level control of the robot this is current mode
robot.writeMode('c');

%% Control Loop
t0 = tic;
for k = 1:length(t) 
    tic

    %% Create Control Law Your Controller goes Here
    e_k  = q_des - q_real(:,k);
    flip = (sign(e_k) ~= sign(e_prev));        % crossed the target
    e_int(flip) = 0;
    upd  = (abs(q_dot_real(:,k)) < 0.05) & (abs(e_k) < 0.3);   % nearly stopped and close
    e_int(upd) = max(min(e_int(upd) + e_k(upd)*t_sample, e_max(upd)), -e_max(upd));
    e_prev = e_k;
    tau_k(:,k) = inverse_controller(q_des, q_real(:,k), qdot_des, q_dot_real(:,k), ...
                                    qdotdot_des, Kp, Kd, p, pf, Ki, e_int);
    torques = [tau_k(1, k), tau_k(2, k), tau_k(3, k), tau_k(4, k)];
    %% This is the mapping to Amperes
    current = torque_to_current(torques);

    %% This is the mapping to mA
    current_mA = current*factor_A_to_mA;
    current_mA = max(min(current_mA, 1000), -1000);
    robot.writeCurrents(current_mA);

    %% Update measurements
    joint_readings = robot.getJointsReadings();
    q_real(:, k+1) = deg2rad(joint_readings(1, :));
    q_dot_real(:, k+1) = deg2rad(joint_readings(2, :));
    current_real(:, k+1) = joint_readings(3, :)*factor_mA_to_A;

    while toc < t_sample
    end
    
    %% Sample time
    dt(k) = toc;
    t_log(k+1) = toc(t0);
end
fprintf('dt mean %.4f  max %.4f  min %.4f\n', mean(dt), max(dt), min(dt));
%% Save data histories at sample k
q_real_k = q_real(:, 1:length(t));
q_dot_real_k = q_dot_real(:, 1:length(t));
current_real_k = current_real(:, 1:length(t));

%% Final Values
tau = inverse_controller(q_des, q_real(:,k+1), qdot_des, q_dot_real(:,k+1), qdotdot_des, Kp, Kd, p, pf, Ki, e_int);
current = torque_to_current(tau)*factor_A_to_mA;
robot.writeCurrents(current); % Write joints to zero position
disp("Movement Complete")


%% --- Plotting Results (Separate Figures) ---

% Create an extended time vector for the states (size N+1 to match q_real, q_dot_real)
%t_ext = [t, t(end) + t_sample];
t_ext = t_log;
% Calculate tracking error for the plots
q_err_real = q_des - q_real;

colors = lines(4); % Generate 4 distinct colors for the joints

% 1. Joint positions qi(t) and desired values qd,i
figure('Name', 'Joint Positions', 'Color', 'w');
hold on;
for i = 1:4
    plot(t_ext, q_real(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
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
    plot(t_ext, q_dot_real(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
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
    plot(t_ext, q_err_real(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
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

I_cmd = torque_to_current(tau_k')*1000;          % [mA], samples x 4
figure; plot(t_log(1:end-1)', I_cmd); yline(1000,'--'); yline(-1000,'--');
title('Commanded current [mA]'); legend('1','2','3','4'); grid on

figure; plot(t_log', current_real'*1000);
title('Measured current [mA]'); legend('1','2','3','4'); grid on

e_ss    = q_des - q_real(:,end);
tau_end = tau_k(:,end)                            % what you commanded at rest
G_end   = G_fun(q_real(:,end), p)                 % gravity at the final pose
tau_res = tau_end - G_end                         % the part from M*Kp*e
I_cmd_end  = I_cmd(end,:)
I_meas_end = current_real(:,end)'*1000