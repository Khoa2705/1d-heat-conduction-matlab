function [x_full, u_full] = solve_ftcs(L, a, T, N, dt)
% Initial conditions
x_full = linspace(0,L,N)';
dx = L / (N - 1);
r = (a * dt) / dx^2;
M = round(T / dt);
% Initial state for u
u = sin(pi * x_full / L);
% Loop 2 times ( for every dt, create new u_new as the state of all 21
% points in the object)
for step = 1 : M
    u_new = zeros(N,1);
    for i = 2 : N-1
        u_new(i) = u(i) + r*(u(i+1) - 2*u(i) + u(i-1));
    end
    u = u_new;
end 
u_full = u;
end