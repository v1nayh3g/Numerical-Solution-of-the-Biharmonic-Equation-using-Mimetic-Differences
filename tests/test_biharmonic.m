%TEST_BIHARMONIC  Regression, physics, and convergence checks (MATLAB or GNU Octave).
%   Run from the repository root:  run('tests/test_biharmonic.m')
%   Errors out on the first failed check, so CI fails loudly.

addpath(fileparts(fileparts(mfilename('fullpath'))));
setup_mole();

%% 1. Exact reproduction of CSRCR2026-13 Table 1 & O(h^2) convergence
k = 2;
Mlist = [10, 20, 40];
h = zeros(3, 1); eInf = zeros(3, 1); eL2 = zeros(3, 1);

for ii = 1:numel(Mlist)
    m = Mlist(ii);
    [U_num, U_exact, A_FF, ~, idx_dir, dx, dy, ~, ~, info] = solve_biharmonic(k, m, m);
    err = U_num - U_exact;
    h(ii) = dx;  eInf(ii) = max(abs(err));  eL2(ii) = sqrt(sum(err.^2) * dx * dy);

    % Clamped plate: u is exactly zero on the eliminated boundary nodes
    assert(all(U_num(idx_dir) == 0), 'Dirichlet nodes are not zero (M=%d)', m);
    % Reduced system has M^2 unknowns: (M+2)^2 nodes minus 4(M+1) boundary nodes
    assert(isequal(size(A_FF), [m^2, m^2]), 'Unexpected A_FF size (M=%d)', m);
    assert(issparse(A_FF), 'A_FF should be sparse');
    assert(info.rel_residual < 1e-10, 'Linear residual too large (M=%d): %.2e', m, info.rel_residual);
end

% Reproduce Table 1 of the paper (M = 10, 20, 40), to the printed digits
paperInf = [2.983e-5; 6.672e-6; 1.532e-6];
paperL2  = [1.369e-5; 2.700e-6; 6.107e-7];
assert(all(abs(eInf - paperInf) ./ paperInf < 5e-4), 'L_inf does not match the paper');
assert(all(abs(eL2  - paperL2)  ./ paperL2  < 5e-4), 'L_2 does not match the paper');

% Second-order convergence
rInf = log(eInf(1:end-1) ./ eInf(2:end)) ./ log(h(1:end-1) ./ h(2:end));
rL2  = log(eL2(1:end-1)  ./ eL2(2:end))  ./ log(h(1:end-1) ./ h(2:end));
assert(all(rInf > 1.9 & rInf < 2.4), 'L_inf rate not ~2');
assert(all(rL2  > 1.9 & rL2  < 2.4), 'L_2 rate not ~2');

%% 2. Physics benchmark: Timoshenko uniformly loaded clamped square plate (f = 1)
%  Classical exact center deflection: u(0.5, 0.5) = 0.001265319...
[U_unif, ~, ~, ~, ~, ~, ~, XS, YS] = solve_biharmonic(2, 40, 40, @(x, y) ones(size(x)));
u_center_40 = max(U_unif);
u_timo = 0.001265319087;
assert(abs(u_center_40 - u_timo) / u_timo < 1e-2, ...
       'Timoshenko uniform-plate deflection off by >1%% (got %.6e)', u_center_40);

%% 3. Rectangular / anisotropic grid (m ~= n) with non-polynomial MMS
u_sin = @(x, y) sin(pi*x).^2 .* sin(pi*y).^2;
f_sin = @(x, y) 4*pi^4 * (4*cos(2*pi*x).*cos(2*pi*y) - cos(2*pi*x) - cos(2*pi*y));
[U1, Ue1] = solve_biharmonic(2, 20, 10, f_sin, u_sin);
[U2, Ue2] = solve_biharmonic(2, 40, 20, f_sin, u_sin);
r_rect = log(max(abs(U1 - Ue1)) / max(abs(U2 - Ue2))) / log(2);
assert(r_rect > 1.85 && r_rect < 2.3, 'Rectangular grid rate not ~2 (got %.2f)', r_rect);

%% 4. Symmetrized inner-corner mode restores machine-precision x <-> y symmetry
opts_sym = struct('corner_mode', 'average');
[U_sym, ~, ~, ~, ~, ~, ~, XSs] = solve_biharmonic(2, 20, 20, f_sin, u_sin, opts_sym);
Umat = reshape(U_sym, size(XSs));
sym_err = max(max(abs(Umat - Umat')));
assert(sym_err < 1e-13, 'Symmetrized corner mode broke x<->y symmetry (%.2e)', sym_err);

fprintf('All tests passed. Paper rates L_inf: %s | L_2: %s | Timoshenko err: %.3f%% | Rect rate: %.2f\n', ...
        mat2str(rInf', 3), mat2str(rL2', 3), 100*abs(u_center_40 - u_timo)/u_timo, r_rect);
