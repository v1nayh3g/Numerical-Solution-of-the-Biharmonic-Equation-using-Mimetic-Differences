%EXP1_PAPER_MMS  Reproduce CSRCR2026-13 Tables 1-2 with V&V diagnostics.
%
%   Runs the 9-grid convergence sequence M = [10 .. 400] for k = 2,
%   computes observed rates, ASME V&V 20 Grid Convergence Index (GCI),
%   relative residuals, timing, sparsity, and condition-number scaling,
%   and exports clean artifacts to ./results/.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_mole();

resdir = fullfile(root, 'results');
if ~exist(resdir, 'dir'), mkdir(resdir); end

k     = 2;
Mlist = [10, 20, 30, 40, 50, 100, 200, 300, 400];
N     = numel(Mlist);

h         = zeros(N, 1);
n_dof     = zeros(N, 1);
errLinf   = zeros(N, 1);
errL2     = zeros(N, 1);
relRes    = zeros(N, 1);
nnzAFF    = zeros(N, 1);
nnzRow    = zeros(N, 1);
tAsm      = zeros(N, 1);
tSol      = zeros(N, 1);
kappaEst  = nan(N, 1);
volPlate  = zeros(N, 1);
uMaxGrid  = zeros(N, 1);

fprintf('=== Experiment 1: CSRCR2026-13 Paper MMS & V&V Audit (k = %d) ===\n', k);
fprintf('   M      h        L_inf        L_2        RelRes     Solve(s)    condest\n');
fprintf('--------------------------------------------------------------------------\n');

save_grids = [10, 20, 40, 50, 100];
fields = struct();

for ii = 1:N
    m = Mlist(ii);
    [U_num, U_exact, A_FF, ~, ~, dx, dy, XS, YS, info] = solve_biharmonic(k, m, m);
    err = U_num - U_exact;

    h(ii)       = dx;
    n_dof(ii)   = info.n_dof;
    errLinf(ii) = max(abs(err));
    errL2(ii)   = sqrt(sum(err.^2) * dx * dy);
    relRes(ii)  = info.rel_residual;
    nnzAFF(ii)  = info.nnz_AFF;
    nnzRow(ii)  = info.nnz_AFF / info.n_dof;
    tAsm(ii)    = info.assembly_time;
    tSol(ii)    = info.solve_time;
    volPlate(ii) = sum(U_num) * dx * dy;
    uMaxGrid(ii) = max(abs(U_num));

    % Estimate 1-norm condition number on grids up to M = 100
    if m <= 100
        kappaEst(ii) = condest(A_FF);
    end

    if ismember(m, save_grids)
        tag = sprintf('M%d', m);
        fields.(['xS_' tag])      = XS(:, 1);
        fields.(['yS_' tag])      = YS(1, :)';
        fields.(['U_num_' tag])   = reshape(U_num, size(XS));
        fields.(['U_exact_' tag]) = reshape(U_exact, size(XS));
    end

    if m == Mlist(end)
        % Save downsampled 400x400 density map + exact micro-block for sparsity zoom
        [ri, ci] = find(A_FF);
        nbins = 400;
        bsize = size(A_FF, 1) / nbins;
        br = min(nbins, floor((ri - 1) / bsize) + 1);
        bc = min(nbins, floor((ci - 1) / bsize) + 1);
        fields.spy400_bins = full(sparse(br, bc, 1, nbins, nbins));

        % Extract a 48x48 micro-block starting near row 1 (shows Neumann + interior!)
        b0 = 1;
        bW = 48;
        [mr, mc] = find(A_FF(b0:b0+bW-1, b0:b0+bW-1));
        fields.block400_r = mr;
        fields.block400_c = mc;
        fields.block400_start = b0;
        fields.block400_size  = bW;

        % Also extract a pure interior 45x45 micro-block around row 800
        i0 = 800;
        iW = 45;
        [ir, ic] = find(A_FF(i0:i0+iW-1, i0:i0+iW-1));
        fields.intblock400_r = ir;
        fields.intblock400_c = ic;
        fields.intblock400_start = i0;
        fields.intblock400_size  = iW;
        fields.n_dof_400 = size(A_FF, 1);
        fields.nnz_400   = nnz(A_FF);
    end

    fprintf('%4d  %7.4f  %9.3e   %9.3e   %8.2e   %7.3f   %10.2e\n', ...
            m, dx, errLinf(ii), errL2(ii), relRes(ii), tSol(ii), kappaEst(ii));
end

%% Consecutive observed rates (Table 2)
rateLinf = [NaN; log(errLinf(1:end-1) ./ errLinf(2:end)) ./ log(h(1:end-1) ./ h(2:end))];
rateL2   = [NaN; log(errL2(1:end-1)   ./ errL2(2:end))   ./ log(h(1:end-1) ./ h(2:end))];

%% Global log-log least-squares slopes (M >= 50 asymptotic region)
idx_asym = Mlist >= 50;
p_fit_inf = polyfit(log(h(idx_asym)), log(errLinf(idx_asym)), 1);
p_fit_l2  = polyfit(log(h(idx_asym)), log(errL2(idx_asym)),   1);

idx_k = ~isnan(kappaEst) & (Mlist' >= 20);
p_fit_k = polyfit(log(h(idx_k)), log(kappaEst(idx_k)), 1);

%% ASME V&V 20 GCI on the 3-grid doubling sequence (M = 100, 200, 400; r = 2)
% Using total displaced plate volume V_h = sum(u_h) * dx * dy (exact = 1/105^2)
% to avoid staggered-node sampling offset near the off-grid peak (2/3, 2/3).
V1 = volPlate(Mlist == 100);
V2 = volPlate(Mlist == 200);
V3 = volPlate(Mlist == 400);
u3 = uMaxGrid(Mlist == 400);
r_ref = 2.0;
eps_21 = abs(V3 - V2);
eps_32 = abs(V2 - V1);
p_gci = log(eps_32 / eps_21) / log(r_ref);
Fs = 1.25;
GCI_fine   = Fs * (eps_21 / abs(V3)) / (r_ref^p_gci - 1);
GCI_medium = Fs * (eps_32 / abs(V2)) / (r_ref^p_gci - 1);
asym_ratio = GCI_medium / (r_ref^p_gci * GCI_fine);

fprintf('\nAsymptotic fits (M >= 50): slope L_inf = %.3f, slope L_2 = %.3f\n', ...
        p_fit_inf(1), p_fit_l2(1));
fprintf('Conditioning scaling (M = 20..100): kappa ~ h^(%.2f)\n', p_fit_k(1));
fprintf('ASME V&V 20 GCI (volume V_h, M=100,200,400): p = %.3f, GCI_fine = %.4e, asym_ratio = %.4f\n', ...
        p_gci, GCI_fine, asym_ratio);

%% M = 5 Method Anatomy (for Figure 2 & interactive explorer)
m5 = 5; dx5 = 1 / m5; nx5 = m5 + 2;
L5 = lap2D(k, m5, dx5, m5, dx5);
A5 = L5 * L5;
BN5 = robinBC2D(k, m5, dx5, m5, dx5, 0, 1);

is_dir5 = false(nx5, nx5);
is_dir5([1, nx5], :) = true; is_dir5(:, [1, nx5]) = true;
is_neu5 = false(nx5, nx5);
is_neu5([2, nx5-1], :) = true; is_neu5(:, [2, nx5-1]) = true;
is_neu5(is_dir5) = false;
idx_dir5  = find(is_dir5(:));
idx_neu5  = find(is_neu5(:));
idx_keep5 = find(~is_dir5(:));

Amod5 = A5;
[Iq, Jq] = ind2sub([nx5, nx5], idx_neu5);
neu_bdy_map5 = zeros(numel(idx_neu5), 4);  % [i_neu, j_neu, i_bdy, j_bdy]
for q = 1:numel(idx_neu5)
    i = Iq(q); j = Jq(q);
    if     i == 2,     ib = 1;   jb = j;
    elseif i == nx5-1, ib = nx5; jb = j;
    elseif j == 2,     ib = i;   jb = 1;
    elseif j == nx5-1, ib = i;   jb = nx5;
    end
    bdy = sub2ind([nx5, nx5], ib, jb);
    Amod5(idx_neu5(q), :) = BN5(bdy, :);
    neu_bdy_map5(q, :) = [i, j, ib, jb];
end
AFF5 = Amod5(idx_keep5, idx_keep5);

xS5 = [0, dx5/2:dx5:1-dx5/2, 1];
[fields.A5_r, fields.A5_c]       = find(A5);
[fields.Amod5_r, fields.Amod5_c] = find(Amod5);
[fields.AFF5_r, fields.AFF5_c]   = find(AFF5);
fields.A5_nnz       = nnz(A5);
fields.Amod5_nnz    = nnz(Amod5);
fields.AFF5_nnz     = nnz(AFF5);
fields.idx_dir5     = idx_dir5;
fields.idx_neu5     = idx_neu5;
fields.idx_keep5    = idx_keep5;
fields.neu_bdy_map5 = neu_bdy_map5;
fields.xS5          = xS5(:);

%% Export CSV
csv_path = fullfile(resdir, 'exp1_convergence.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'M,h,n_dof,L_inf,L_2,rate_Linf,rate_L2,rel_residual,nnz_AFF,nnz_per_row,assembly_s,solve_s,condest_AFF\n');
for ii = 1:N
    fprintf(fid, '%d,%.10g,%d,%.10e,%.10e,%.6f,%.6f,%.6e,%d,%.4f,%.6f,%.6f,%.6e\n', ...
            Mlist(ii), h(ii), n_dof(ii), errLinf(ii), errL2(ii), ...
            rateLinf(ii), rateL2(ii), relRes(ii), nnzAFF(ii), nnzRow(ii), ...
            tAsm(ii), tSol(ii), kappaEst(ii));
end
fclose(fid);

%% Export JSON summary (Octave & MATLAB portable)
json_path = fullfile(resdir, 'exp1_summary.json');
fid = fopen(json_path, 'w');
fprintf(fid, '{\n');
fprintf(fid, '  "experiment": "exp1_paper_mms",\n');
fprintf(fid, '  "k": %d,\n', k);
fprintf(fid, '  "slope_Linf_asym": %.6f,\n', p_fit_inf(1));
fprintf(fid, '  "slope_L2_asym": %.6f,\n', p_fit_l2(1));
fprintf(fid, '  "cond_exponent": %.6f,\n', p_fit_k(1));
fprintf(fid, '  "gci_p_volume": %.6f,\n', p_gci);
fprintf(fid, '  "gci_fine_rel": %.6e,\n', GCI_fine);
fprintf(fid, '  "gci_medium_rel": %.6e,\n', GCI_medium);
fprintf(fid, '  "gci_asymptotic_ratio": %.6f,\n', asym_ratio);
fprintf(fid, '  "u_max_M400": %.10e,\n', u3);
fprintf(fid, '  "u_max_exact": %.10e,\n', (2/3)^8 * (1/3)^4);
fprintf(fid, '  "M400_n_dof": %d,\n', n_dof(end));
fprintf(fid, '  "M400_nnz": %d,\n', nnzAFF(end));
fprintf(fid, '  "M400_density_pct": %.6f\n', 100 * nnzAFF(end) / (n_dof(end)^2));
fprintf(fid, '}\n');
fclose(fid);

%% Export fields (-v7 for seamless SciPy loadmat)
mat_path = fullfile(resdir, 'exp1_fields.mat');
save(mat_path, '-struct', 'fields', '-v7');
fprintf('Saved %s, %s, and %s\n', csv_path, json_path, mat_path);
