function [u_exact] = exact_solution(x, T, L, a)
u_exact = exp(-a * (pi/L)^2 * T) * sin(pi * x / L);
end