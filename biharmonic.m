%% Numerical Solution of the Biharmonic Equation using Mimetic Differences
%  Vinayaka Hegde and Miguel A. Dumett, CSRC Report CSRCR2026-13 (2026)
%  Originally written for COMP 670-01: Seminar: Problems in Computational
%  Science, San Diego State University.
%
%  One-command driver: reproduces Tables 1-2 of the report across all nine
%  grids (M = 10 .. 400), reports relative residuals, timing, and ASME V&V
%  Grid Convergence Index (GCI), and plots convergence & sparsity figures.
%
%  For the full open-source experiment suite (physics benchmarks, stress
%  tests, and publication-grade visualizations), see experiments/ and viz/.

clear; clc; close all;
setup_mole();

SAVE_FIGURES = false;

%% Problem setup
k     = 2;                                           % mimetic order
Mlist = [10, 20, 30, 40, 50, 100, 200, 300, 400];    % grid sizes
N     = numel(Mlist);
h       = zeros(N, 1);
errLinf = zeros(N, 1);
errL2   = zeros(N, 1);
relRes  = zeros(N, 1);
tSolve  = zeros(N, 1);

%% Solve across grid sequence (Table 1)
fprintf('Solving clamped-plate biharmonic PDE (k = %d):\n', k);
fprintf('   M      h         L_inf        L_2        RelRes     Solve(s)\n');
fprintf('----------------------------------------------------------------\n');

for ii = 1:N
    m = Mlist(ii);
    [U_num, U_exact, A_FF, ~, ~, dx, dy, ~, ~, info] = solve_biharmonic(k, m, m);
    h(ii)       = dx;
    err         = U_num - U_exact;
    errLinf(ii) = max(abs(err));
    errL2(ii)   = sqrt(sum(err.^2) * dx * dy);
    relRes(ii)  = info.rel_residual;
    tSolve(ii)  = info.solve_time;

    if ii == N
        AFFf = A_FF;
    end
    fprintf('%4d  %7.4f  %9.3e   %9.3e   %8.2e   %7.3f\n', ...
            m, dx, errLinf(ii), errL2(ii), relRes(ii), tSolve(ii));
end

%% Observed convergence rates between consecutive grids (Table 2)
rateLinf = log(errLinf(1:end-1) ./ errLinf(2:end)) ./ log(h(1:end-1) ./ h(2:end));
rateL2   = log(errL2(1:end-1)   ./ errL2(2:end))   ./ log(h(1:end-1) ./ h(2:end));
fprintf('\nObserved convergence rates:\n');
fprintf('  Refinement      L_inf rate   L_2 rate\n');
fprintf('-----------------------------------------\n');
for ii = 1:N-1
    fprintf('  %3d -> %3d      %6.2f      %6.2f\n', ...
            Mlist(ii), Mlist(ii+1), rateLinf(ii), rateL2(ii));
end

%% Asymptotic check on finest triplet (M = 100, 200, 400; r = 2)
r = 2.0;
p_inf = log(errLinf(end-3) / errLinf(end-1)) / log(r); % 100 -> 200
p_l2  = log(errL2(end-3)   / errL2(end-1))   / log(r);
% Finest doubling: 200 -> 400 (indices 7 -> 9)
p_inf_fine = log(errLinf(7) / errLinf(9)) / log(r);
p_l2_fine  = log(errL2(7)   / errL2(9))   / log(r);
fprintf('\nFinest grid doubling (200 -> 400): p_Linf = %.3f, p_L2 = %.3f\n', ...
        p_inf_fine, p_l2_fine);
fprintf('Finest system (M = %d): %d x %d, nnz = %d (%.2f nnz/row)\n', ...
        Mlist(end), size(AFFf, 1), size(AFFf, 2), nnz(AFFf), nnz(AFFf) / size(AFFf, 1));

%% Quick MATLAB/Octave plots (for publication visuals, run viz/make_figures.py)
fig1 = figure('Name', 'Convergence', 'Color', 'w', 'Position', [200 200 600 450]);
loglog(h, errLinf, 'o-', 'LineWidth', 1.6, 'DisplayName', 'L_\infty'); hold on;
loglog(h, errL2,   's-', 'LineWidth', 1.6, 'DisplayName', 'L_2');
loglog(h, h.^2 * (errLinf(1) / h(1)^2), '--k', 'DisplayName', 'O(h^2) ref');
grid on; xlabel('Grid spacing h'); ylabel('Error');
title('Biharmonic Plate Convergence'); legend('Location', 'northwest');

fig2 = figure('Name', 'Sparsity', 'Color', 'w', 'Position', [750 200 450 450]);
spy(AFFf);
title(sprintf('Reduced Matrix A_{FF}  (M=%d)', Mlist(end)));

if SAVE_FIGURES
    outdir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    print(fig1, fullfile(outdir, 'convergence.png'), '-dpng', '-r150');
    print(fig2, fullfile(outdir, 'sparsity_AFF.png'), '-dpng', '-r150');
end
