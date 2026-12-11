%% Setup robot
clc, clear all, close all;

%% Add Subfolder
addpath("Communication_Code");
addpath("generated_dynamics")
run_tag = 'IDC_real';
    
%% Define robot
robot = Robot();

robot.writeTime(2.0)
robot.writeMode('p') %sets it to position command.
robot.writeJoints(rad2deg([0,0,0,0]))
%robot.writeJoints(rad2deg([0.1,0.1,0.1,0])); %go home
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
dt = zeros(1,length(t)+1);
tau_real = zeros(4, length(t)+1);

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

Kp = diag([75, 250, 270, 700]);
Kd = diag([8, 12, 13, 0.005]);


%% Define the type of low level control of the robot this is current mode
robot.writeMode('c');

%% Control Loop
for k = 1:length(t) 
    tic

    %% Create Control Law Your Controller goes Here
    tau_k(:, k) = inverse_controller(q_des, q_real(:,k), qdot_des, q_dot_real(:,k), qdotdot_des, Kp, Kd, p);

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
    tau_real(:, k+1) = current_to_torque(current_real(:, k+1));
    while toc < t_sample
    end
    
    %% Sample time
    dt(k) = toc;
    mean(dt(1:end-1))
    max(dt(1:end-1))
end

%% Save data histories at sample k
q_real_k = q_real(:, 1:length(t));
q_dot_real_k = q_dot_real(:, 1:length(t));
current_real_k = current_real(:, 1:length(t));


%% Final Values
tau = inverse_controller(q_des, q_real(:,k+1), qdot_des, q_dot_real(:,k+1), qdotdot_des, Kp, Kd, p);
current = torque_to_current(tau)*factor_A_to_mA;
robot.writeCurrents(current); % Write joints to zero position
disp("Movement Complete")
disp("Final Q error:");
disp(q_des-q_real(:,length(t)+1));

%% --- Plotting Results (Separate Figures) ---
% Calculate tracking error for the plots
q_err_real = q_des - q_real;
% Create an extended time vector for the states (size N+1 to match q_real, q_dot_real)
t_ext = [t, t(end) + t_sample];
%% --- RMSE, Final Error & Save to Single .mat File ---                     
rmse = sqrt(mean(q_err_real.^2, 2));                                        
final_err = q_err_real(:, end);                                                  
fprintf('\n=== %s Results ===\n', run_tag);                                 
disp(table((1:4)', rmse, final_err, ...                                     
    'VariableNames', {'Joint', 'RMSE_rad', 'FinalErr_rad'}));               

data_dir = fullfile(pwd, 'Data');                                           
if ~exist(data_dir, 'dir'), mkdir(data_dir); end                            
mat_file = fullfile(data_dir, 'IDC_REAL.mat');                    
save(fullfile(data_dir, [run_tag, '.mat']), 't', 'q_real_k', 'q_dot_real_k', 'current_real_k', 'tau_k');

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
for i = 1:4
    plot(t, tau_k(i,:), 'Color', colors(i,:), 'LineWidth', 1.5);
end
for i = 1:4
    plot(t_ext, tau_real(i,:), '--', 'Color', colors(i,:), 'LineWidth', 1.5);
end
hold off;
title('Control Torques \tau_i(t)');
xlabel('Time [s]');
ylabel('Torque [N\cdot m]');
legend('\tau_1', '\tau_2', '\tau_3', '\tau_4', ...
       '\tau_{meas,1}', '\tau_{meas,2}', '\tau_{meas,3}', '\tau_{meas,4}', ...
       'Location', 'best');
grid on;