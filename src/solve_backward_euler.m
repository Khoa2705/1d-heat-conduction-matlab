function [x_full, u_full] = solve_backward_euler(L, a, T, N, dt)
% Initial conditions
x_full = transpose(linspace(0,L,N));
x = x_full(2:end-1);
dx = L / (N - 1);
r = (a * dt) / dx^2;
M = round(T / dt);
n = N-2;
% Create Matrix A and function for u
I = speye(n);
e = ones(n,1);
MatrixA = spdiags([-r*e, 2*r*e, -r*e], [-1, 0, 1], n, n) + I;
u = sin(pi / L * x);
% Solve for every u
for step = 1:M
    u_new = MatrixA \ u;
    u = u_new;
end
% Exact u_full
u_full = [0; u; 0];
end