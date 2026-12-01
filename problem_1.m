%% Task 1: Inverse Dynamics Control
clc, clear all, close all;

%% Paths
addpath("Identification");
addpath("Communication_Code");
addpath("generated_dynamics");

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

%% Desired states for each joint
q(:, 1) = [0.1, 0.1, 0.1, 0]';

q_des = [1.5, -0.35, 0.30, 0.15]';
qdot_des = [0, 0, 0, 0]';
qdotdot_des = [0, 0, 0, 0]';

Kp = 100;
Kd = 25;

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
    tau_k(:, k) = inverse_controller(q_des, q(:,k), qdot_des, qdot(:,k), qdotdot_des, Kp, Kd, p);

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

    q_err(:, k+1) = q_des - q(:, k+1);

    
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