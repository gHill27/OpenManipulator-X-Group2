%% Setup robot
clc, clear all, close all;

%% Add Subfolder
addpath("Communication_Code");
addpath("generated_dynamics")

%% Define robot
robot = Robot();

robot.writeTime(2.0)
robot.writeMode('p') %sets it to position command.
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

Kp = diag([10, 10, 10, 10]);
Kd = diag([2, 2, 2, 2]);
rho = 0.5;

%% Define the type of low level control of the robot this is current mode
robot.writeMode('c');

%% Control Loop
for k = 1:length(t) 
    tic

    %% Create Control Law Your Controller goes Here
    tau_k(:, k) = robust_controller(q_des, q_real(:,k), qdot_des, q_dot_real(:,k), qdotdot_des, Kp, Kd, rho, p);

    torques = [tau_k(1, k), tau_k(2, k), tau_k(3, k), tau_k(4, k)];
    %% This is the mapping to Amperes
    current = torque_to_current(torques);

    %% This is the mapping to mA
    current_mA = current*factor_A_to_mA;

    robot.writeCurrents(current_mA);

    while toc < t_sample
    end

    %% Sample time
    dt(k) = toc;

    %% Update measurements
    joint_readings = robot.getJointsReadings();
    q_real(:, k+1) = deg2rad(joint_readings(1, :));
    q_dot_real(:, k+1) = deg2rad(joint_readings(2, :));
    current_real(:, k+1) = joint_readings(3, :)*factor_mA_to_A;

end

%% Save data histories at sample k
q_real_k = q_real(:, 1:length(t));
q_dot_real_k = q_dot_real(:, 1:length(t));
current_real_k = current_real(:, 1:length(t));

%% Final Values
tau = inverse_controller(q_des, q_real(:,k), qdot_des, q_dot_real(:,k), qdotdot_des, Kp, Kd, p);
current = torque_to_current(tau)*factor_A_to_mA;
robot.writeCurrents(current); % Write joints to zero position
disp("Movement Complete")

figure(1)
q_desired = [0.5, -0.35, 0.30, 0.15]';
tau_all = tau_k;

figure(1)
for i = 1:4
    subplot(2,2,i)
    plot(t, q_desired(i,:), 'r.')
    hold on
    plot(t, q_real(i,1:length(t)), 'b.')
    xlabel('Time [s]')
    ylabel(['q', num2str(i), ' [rad]'])
    title(['Joint ', num2str(i), ' Angle'])
    legend('Desired', 'Current', 'Location', 'best')
    grid on
end

figure(2)
for i = 1:4
    subplot(2,2,i)
    plot(t, q_dot_real(i,1:length(t)), 'k.')
    xlabel('Time [s]')
    ylabel(['dq', num2str(i), ' [rad/s]'])
    title(['Joint ', num2str(i), ' Velocity'])
    grid on
end

figure(3)
for i = 1:4
    subplot(2,2,i)
    plot(t, tau_all(i,:), 'm.')
    xlabel('Time [s]')
    ylabel(['tau', num2str(i), ' [Nm]'])
    title(['Joint ', num2str(i), ' Control Torque'])
    grid on
end