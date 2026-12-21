function [x_full, u_full, t_full, u_hist] = solve_crank_nicolson(L, a, T, N, dt)
% Initial conditions
x_full = transpose(linspace(0,L,N));
x = x_full(2:end-1);
dx = L / (N - 1);
r = (a * dt) / dx^2;
M = round(T / dt);
n = N-2;
% Create matrix A and B
I = speye(n);
e = ones(n,1);
A = spdiags([-r/2*e,r*e,-r/2*e], [-1,0,1], n, n) + I;
B = spdiags([r/2*e,-r*e,r/2*e], [-1,0,1], n, n) + I;
u = sin(pi / L * x);
% Create u_hist with size (M+1) x N because imagine the row as the index of
% time (the snapshot of every point in the beam at a point in time) and N
% is the number of point in the beam
if nargout > 3    
    t_full = linspace(0, T, M+1);
    u_hist = zeros(M+1, N);
    u_hist(1, :) =  transpose([0; u; 0]);
end
% Compute for u 
for step = 1:M
    u_new = A \ (B * u); % Note that after the loop, u_new only store the last temp so we create u_his to store all the times
    u = u_new;
    if nargout > 3
        u_hist(step+1, :) = transpose([0; u_new; 0]); % u_new has size n-2 it doesn't store the first and last positions (which is 0°C)
    end
end
% Exact u_full
u_full = [0; u; 0];
end