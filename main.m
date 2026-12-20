clear; clc; close all; addpath('src')
% Initial conditions
L = 1; a = 0.01; T = 5; N = 21; dt_list = [0.1, 0.05, 0.025, 0.0125];
% Error and time matrix
err_ftcs  = zeros(size(dt_list));
err_be    = zeros(size(dt_list));
err_cn    = zeros(size(dt_list));
time_ftcs = zeros(size(dt_list)); 
time_be   = zeros(size(dt_list)); 
time_cn   = zeros(size(dt_list));
% Loop
for k = 1:length(dt_list)
    dt = dt_list(k);
    % Calculate time
    tic; [x, u_ftcs] = solve_ftcs(L,a,T,N,dt); time_ftcs(k) = toc;
    tic; [~, u_be] = solve_backward_euler(L,a,T,N,dt); time_be(k) = toc;
    tic; [~, u_cn] = solve_crank_nicolson(L,a,T,N,dt); time_cn(k) = toc;
    % Exact solution
    [u_exact] = exact_solution(x,T,L,a);
    % Calculate error
    err_ftcs(k) = max(abs(u_ftcs - u_exact));
    err_be(k)   = max(abs(u_be - u_exact));
    err_cn(k)   = max(abs(u_cn - u_exact));
end
% Figures for errors
figure;
loglog(dt_list, err_ftcs, "-o", LineWidth=1.5); hold on
loglog(dt_list, err_be, "y-s", LineWidth=1.5);
loglog(dt_list, err_cn, "r--^", LineWidth=1.5);
grid on;
title("Error Comparison");
xlabel("Variations of dt (s)"); ylabel("Maximum error");
legend("FTCS", "Backward Euler", "Crank-Nicolson");
exportgraphics(gcf, 'figures/error_comparison.png', Resolution=300);
% Figures for time
figure;
loglog(dt_list, time_ftcs, "-o", LineWidth=1.5); hold on;
loglog(dt_list, time_be, "y-s", LineWidth=1.5);
loglog(dt_list, time_cn, "r--^", LineWidth=1.5);
grid on;
title("Runtime Comparison");
xlabel("Variations of dt (s)"); ylabel("Execution Time (s)");
legend("FTCS", "Backward Euler", "Crank-Nicolson");
exportgraphics(gcf, 'figures/runtime_comparison.png', Resolution=300);
% 2D and 3D figures for Crank-Nicolson method
[x_figure, ~, t_figure, u_hist] = solve_crank_nicolson(L, a, T, 51, 0.05);
plot_heat(x_figure,t_figure, u_hist)