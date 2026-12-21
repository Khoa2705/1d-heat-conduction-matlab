clear; clc; close all; addpath('src')
if ~exist('figures', 'dir'), mkdir('figures'); end
% Initial conditions
L = 1; a = 0.01; T = 5; N = 10001; dt_list = [0.2, 0.1, 0.05, 0.025];
% Error and time matrix
err_be    = zeros(size(dt_list));
err_cn    = zeros(size(dt_list));
% Loop
for k = 1:length(dt_list)
    dt = dt_list(k);
    [x, u_be] = solve_backward_euler(L,a,T,N,dt);
    [~, u_cn] = solve_crank_nicolson(L,a,T,N,dt);
    % Exact solution
    [u_exact] = exact_solution(x,T,L,a);
    % Calculate error
    err_be(k) = max(abs(u_be - u_exact));
    err_cn(k) = max(abs(u_cn - u_exact));
end
slope_be = polyfit(log(dt_list), log(err_be), 1);
slope_cn = polyfit(log(dt_list), log(err_cn), 1);
fprintf('Temporal order -> BE: %.2f | CN: %.2f\n', slope_be(1), slope_cn(1));
% Figures for errors
figure;
loglog(dt_list, err_be, "b-s", LineWidth=1.5); hold on
loglog(dt_list, err_cn, "r--^", LineWidth=1.5);
grid on;
title("Temporal Convergence (N = 10001)");
xlabel("Time step dt"); ylabel("Maximum error");
legend("Backward Euler", "Crank-Nicolson");
exportgraphics(gcf, 'figures/temporal_convergence.png', Resolution=300);
% Benchmark runtime with timeit (N = 501, T = 1)
dt_time   = [1e-4, 5e-5, 2.5e-5, 1.25e-5];
time_ftcs = zeros(size(dt_time));
time_be   = zeros(size(dt_time));
time_cn   = zeros(size(dt_time));
for k = 1:length(dt_time)
    dt = dt_time(k);
    time_ftcs(k) = timeit(@() call_solver(@solve_ftcs, L, a, 1, 501, dt));
    time_be(k)   = timeit(@() call_solver(@solve_backward_euler, L, a, 1, 501, dt));
    time_cn(k)   = timeit(@() call_solver(@solve_crank_nicolson, L, a, 1, 501, dt));
end
% Figures for time
figure;
loglog(dt_time, time_ftcs, "-o", LineWidth=1.5); hold on;
loglog(dt_time, time_be, "g-s", LineWidth=1.5);
loglog(dt_time, time_cn, "r--^", LineWidth=1.5);
grid on;
title("Runtime Comparison (N = 501, T = 1)");
xlabel("Time step dt"); ylabel("Execution Time (s)");
legend("FTCS", "Backward Euler", "Crank-Nicolson");
exportgraphics(gcf, 'figures/runtime_comparison.png', Resolution=300);
% 2D and 3D figures for Crank-Nicolson method
[x_figure, ~, t_figure, u_hist] = solve_crank_nicolson(L, a, T, 51, 0.05);
plot_heat(x_figure,t_figure, u_hist)
function u = call_solver(solver_fn, L, a, T, N, dt)
[~, u] = solver_fn(L, a, T, N, dt);
end