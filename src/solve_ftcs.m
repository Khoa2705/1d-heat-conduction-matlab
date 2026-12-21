function [x_full, u_full] = solve_ftcs(L, a, T, N, dt)
% Initial conditions
x_full = linspace(0,L,N)';
dx = L / (N - 1);
r = (a * dt) / dx^2;
if r > 0.5
    warning('solve_ftcs:Unstable', 'r = %.3f > 0.5; FTCS method is unstable.', r);
end
M = round(T / dt);
% Initial state for u
u = sin(pi * x_full / L);
% Loop 2 times ( for every dt, create new u_new as the state of all 21
% points in the object) (old)
% New: Cut out the second loop and put them into u instead of creating a
% u_new
for step = 1 : M
    u(2:end-1) = u(2:end-1) + r*(u(3:end) - 2*u(2:end-1) + u(1:end-2));
end 
u_full = u;
end
