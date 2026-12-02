%MAKE_FIGURES  Regenerate every figure in ./figures (MATLAB or GNU Octave).
%   Run from the repository root:  run('tools/make_figures.m')

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_mole();
outdir = fullfile(root, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
k = 2;
savepng = @(f, name) print(f, fullfile(outdir, name), '-dpng', '-r150');

%% 1. Solution and pointwise error at M = 100
M = 100;
[U_num, U_exact, ~, ~, ~, dx, ~, XS, YS] = solve_biharmonic(k, M, M);
Un = reshape(U_num, size(XS));
Er = reshape(abs(U_num - U_exact), size(XS));

f = figure('Color','w','Position',[100 100 1100 420]);
subplot(1,2,1);
surf(XS, YS, Un, 'EdgeColor','none'); view(-35, 30); colorbar;
xlabel('x'); ylabel('y'); zlabel('u');
title(sprintf('Numerical solution u_{num}  (M=%d)', M));
subplot(1,2,2);
contourf(XS, YS, Er, 20, 'LineColor','none'); axis square; colorbar;
xlabel('x'); ylabel('y');
title(sprintf('Pointwise error |u_{num} - u_{exact}|  (M=%d)', M));
savepng(f, 'solution_and_error.png');

%% 2. How the matrix evolves under the BC strategy (M = 5)
m = 5; dx = 1/m;
L2D = lap2D(k, m, dx, m, dx);
A   = L2D * L2D;
[~, ~, A_FF] = solve_biharmonic(k, m, m);
nx = m + 2;
is_dir = false(nx); is_dir([1 nx],:) = true; is_dir(:,[1 nx]) = true;
is_neu = false(nx); is_neu([2 nx-1],:) = true; is_neu(:,[2 nx-1]) = true;
is_neu(is_dir) = false;
BN = robinBC2D(k, m, dx, m, dx, 0, 1);
A_mod = A; idx_neu = find(is_neu(:));
[Iq, Jq] = ind2sub([nx nx], idx_neu);
for q = 1:numel(idx_neu)
    i = Iq(q); j = Jq(q);
    if j == 2, ib = i; jb = 1; elseif j == nx-1, ib = i; jb = nx;
    elseif i == 2, ib = 1; jb = j; else, ib = nx; jb = j; end
    A_mod(idx_neu(q), :) = BN(sub2ind([nx nx], ib, jb), :);
end

f = figure('Color','w','Position',[100 100 1200 420]);
subplot(1,3,1); spy(A);
title(sprintf('(a) A = L_{2D}^2   %dx%d, nnz = %d', size(A,1), size(A,2), nnz(A)));
subplot(1,3,2); hold on;
for r = idx_neu'
    plot([0 size(A,2)+1], [r r], '-', 'Color', [1 0.82 0.55], 'LineWidth', 1.2);
end
[rm, cm] = find(A_mod);
is_nr = ismember(rm, idx_neu);
plot(cm(~is_nr), rm(~is_nr), '.', 'Color', [0.20 0.25 0.33], 'MarkerSize', 6);
plot(cm(is_nr),  rm(is_nr),  '.', 'Color', [0.84 0.37 0.00], 'MarkerSize', 8);
set(gca, 'YDir', 'reverse'); xlim([0 size(A,2)+1]); ylim([0 size(A,1)+1]); axis square;
title(sprintf('(b) Neumann rows replaced (%d rows, nnz = %d)', numel(idx_neu), nnz(A_mod)));
subplot(1,3,3); spy(A_FF);
title(sprintf('(c) Dirichlet eliminated: A_{FF}  %dx%d, nnz = %d', ...
      size(A_FF,1), size(A_FF,2), nnz(A_FF)));
savepng(f, 'bc_strategy_M5.png');

%% 3. Convergence (Figure 4) and sparsity at M = 400 (Figure 5)
Mlist = [10, 20, 30, 40, 50, 100, 200, 300, 400];
h = zeros(size(Mlist)); eInf = h; eL2 = h;
for ii = 1:numel(Mlist)
    [U_num, U_exact, A_FF, ~, ~, dx, dy] = solve_biharmonic(k, Mlist(ii), Mlist(ii));
    e = U_num - U_exact;
    h(ii) = dx; eInf(ii) = max(abs(e)); eL2(ii) = sqrt(sum(e.^2)*dx*dy);
end

f = figure('Color','w','Position',[100 100 620 460]);
loglog(h, eInf, 'o-', 'LineWidth',1.6); hold on;
loglog(h, eL2,  's-', 'LineWidth',1.6);
loglog(h, h.^2 * (eInf(1)/h(1)^2), '--k');
grid on; xlabel('Grid spacing h'); ylabel('Error');
legend({'L_\infty', 'L_2', 'O(h^2) ref'}, 'Location','northwest');
title('Biharmonic Plate Convergence');
savepng(f, 'convergence.png');

f = figure('Color','w','Position',[100 100 480 460]);
spy(A_FF);
title(sprintf('Reduced Matrix A_{FF}  (M=%d)', Mlist(end)));
savepng(f, 'sparsity_AFF.png');

fprintf('Figures written to %s\n', outdir);
