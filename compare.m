%% Compare Simulation vs. Robot Results
clc; clear; close all;

d = load(fullfile(pwd, 'data', 'experiment_data.mat'));
Joint = (1:4)';

disp('=== RMSE Comparison [rad] ===');
disp(table(Joint, d.IDC_sim.rmse, d.IDC_robot.rmse, d.PD_sim.rmse, d.PD_robot.rmse, ...
    'VariableNames', {'Joint', 'IDC_Sim', 'IDC_Robot', 'PD_Sim', 'PD_Robot'}));

disp('=== Final Tracking Error Comparison [rad] ===');
disp(table(Joint, d.IDC_sim.final_err, d.IDC_robot.final_err, d.PD_sim.final_err, d.PD_robot.final_err, ...
    'VariableNames', {'Joint', 'IDC_Sim', 'IDC_Robot', 'PD_Sim', 'PD_Robot'}));

%% Grouped RMSE Comparison Plot
rmse_mat = [d.IDC_sim.rmse, d.IDC_robot.rmse, d.PD_sim.rmse, d.PD_robot.rmse];

figure('Name', 'RMSE Comparison', 'Color', 'w');
bar(1:4, rmse_mat);
title('Joint Tracking RMSE: Simulation vs. Robot');
xlabel('Joint');
ylabel('RMSE [rad]');
xticks(1:4);
xticklabels({'Joint 1', 'Joint 2', 'Joint 3', 'Joint 4'});
legend('IDC Sim', 'IDC Robot', 'PD Sim', 'PD Robot', 'Location', 'best');
grid on;