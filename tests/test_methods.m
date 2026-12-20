function tests = test_methods
    tests = functiontests(localfunctions);
end

function testBoundaryConditions(testCase)
    L = 1; a = 0.01; T = 1; N = 21; dt = 0.05;
    [~, u_ftcs]           = solve_ftcs(L, a, T, N, dt);
    [~, u_backward_euler] = solve_backward_euler(L, a, T, N, dt);
    [~, u_crank_nicolson] = solve_crank_nicolson(L, a, T, N, dt);
    verifyEqual(testCase, u_ftcs(1), 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, u_ftcs(end), 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, u_backward_euler(1), 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, u_backward_euler(end), 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, u_crank_nicolson(1), 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, u_crank_nicolson(end), 0, 'AbsTol', 1e-12);
end

function testPhysicalBehavior(testCase)
    L = 1; a = 0.01; T = 1; N = 21; dt = 0.05;
    [~, u_ftcs]           = solve_ftcs(L, a, T, N, dt);
    [~, u_backward_euler] = solve_backward_euler(L, a, T, N, dt);
    [~, u_crank_nicolson] = solve_crank_nicolson(L, a, T, N, dt);
    verifyGreaterThanOrEqual(testCase, min(u_ftcs), 0);
    verifyLessThan(testCase, max(u_ftcs), 1);
    verifyGreaterThanOrEqual(testCase, min(u_backward_euler), 0);
    verifyLessThan(testCase, max(u_backward_euler), 1);
    verifyGreaterThanOrEqual(testCase, min(u_crank_nicolson), 0);
    verifyLessThan(testCase, max(u_crank_nicolson), 1);
end

function testAccuracyAndOrder(testCase)
    L = 1; a = 0.01; T = 1; N = 101; dt = 0.002;
    [x, u_ftcs]           = solve_ftcs(L, a, T, N, dt);
    [~, u_backward_euler] = solve_backward_euler(L, a, T, N, dt);
    [~, u_crank_nicolson] = solve_crank_nicolson(L, a, T, N, dt);
    [u_exact]             = exact_solution(x, T, L, a);
    verifyLessThan(testCase, max(abs(u_exact - u_ftcs)), 1e-2);
    verifyLessThan(testCase, max(abs(u_exact - u_backward_euler)), 1e-2);
    verifyLessThan(testCase, max(abs(u_exact - u_crank_nicolson)), 1e-2);
    verifyLessThan(testCase, max(abs(u_exact - u_crank_nicolson)), max(abs(u_exact - u_backward_euler)));
end