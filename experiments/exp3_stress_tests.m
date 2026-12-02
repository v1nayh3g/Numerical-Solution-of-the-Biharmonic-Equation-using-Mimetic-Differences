%EXP3_STRESS_TESTS  Honest stress tests & numerical limits of the BC strategy.
%
%   1. Rectangular & anisotropic plates (m ~= n, Lx ~= Ly) verifying O(h^2).
%   2. Inner-corner Neumann tie-breaker audit: 'x_first' (paper) vs 'average'
%      measuring x <-> y symmetry error max|U - U'| and accuracy.
%   3. Higher-order exploration (k = 4) with the single-ring BC strategy,
%      honestly documenting observed order and where extra boundary treatment
%      is needed for O(h^4).

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_mole();

resdir = fullfile(root, 'results');
if ~exist(resdir, 'dir'), mkdir(resdir); end

rows = {};
row_idx = 0;

%% 1. Rectangular physical plate [0, 2] x [0, 1] with anisotropic grid
Lx = 2.0; Ly = 1.0;
u_rect = @(X, Y) sin(pi*X/Lx).^2 .* sin(pi*Y/Ly).^2;
f_rect = @(X, Y) ...
    -8*(pi/Lx)^4 * cos(2*pi*X/Lx) .* sin(pi*Y/Ly).^2 ...
  +  8*(pi/Lx)^2 * (pi/Ly)^2 * cos(2*pi*X/Lx) .* cos(2*pi*Y/Ly) ...
  -  8*(pi/Ly)^4 * sin(pi*X/Lx).^2 .* cos(2*pi*Y/Ly);

m_rect = [20, 40, 80, 160];
n_rect = [10, 20, 40,  80];
eInf_r = zeros(4, 1); eL2_r = zeros(4, 1);

fprintf('=== Experiment 3A: Rectangular Plate [0,2]x[0,1] (m ~= n, k = 2) ===\n');
for ii = 1:4
    opts = struct('Lx', Lx, 'Ly', Ly, 'corner_mode', 'x_first');
    [U, Ue, ~, ~, ~, dx, dy] = solve_biharmonic(2, m_rect(ii), n_rect(ii), f_rect, u_rect, opts);
    e = U - Ue;
    eInf_r(ii) = max(abs(e));
    eL2_r(ii)  = sqrt(sum(e.^2) * dx * dy);
    rInf = NaN; rL2 = NaN;
    if ii > 1
        rInf = log(eInf_r(ii-1)/eInf_r(ii)) / log(2);
        rL2  = log(eL2_r(ii-1)/eL2_r(ii))   / log(2);
    end
    fprintf('  (%3d x %2d)  L_inf = %.3e (rate %5.2f) | L_2 = %.3e (rate %5.2f)\n', ...
            m_rect(ii), n_rect(ii), eInf_r(ii), rInf, eL2_r(ii), rL2);
    row_idx = row_idx + 1;
    rows{row_idx} = {'rect_2x1', sprintf('%dx%d', m_rect(ii), n_rect(ii)), ...
                     2, m_rect(ii), n_rect(ii), Lx, Ly, 'x_first', ...
                     eInf_r(ii), eL2_r(ii), NaN, rInf, rL2};
end

%% 2. Inner-corner symmetry audit: 'x_first' vs 'average' on sin^2(pi x) sin^2(pi y)
u_sin = @(X, Y) sin(pi*X).^2 .* sin(pi*Y).^2;
f_sin = @(X, Y) 4*pi^4 * (4*cos(2*pi*X).*cos(2*pi*Y) - cos(2*pi*X) - cos(2*pi*Y));
M_sym = [10, 20, 40, 80];
modes = {'x_first', 'average'};

fprintf('\n=== Experiment 3B: Inner-Corner Symmetry Audit (x_first vs average) ===\n');
sym_summary = struct();
for c = 1:2
    cmode = modes{c};
    eI = zeros(4, 1); e2 = zeros(4, 1); se = zeros(4, 1);
    for ii = 1:4
        m = M_sym(ii);
        opts = struct('corner_mode', cmode);
        [U, Ue, ~, ~, ~, dx, dy, XS] = solve_biharmonic(2, m, m, f_sin, u_sin, opts);
        e = U - Ue;
        Umat = reshape(U, size(XS));
        eI(ii) = max(abs(e));
        e2(ii) = sqrt(sum(e.^2) * dx * dy);
        se(ii) = max(max(abs(Umat - Umat')));
        rInf = NaN; rL2 = NaN;
        if ii > 1
            rInf = log(eI(ii-1)/eI(ii)) / log(2);
            rL2  = log(e2(ii-1)/e2(ii)) / log(2);
        end
        fprintf('  %-7s  M=%2d  L_inf=%.3e (%.2f)  L_2=%.3e (%.2f)  sym_err=%.2e\n', ...
                cmode, m, eI(ii), rInf, e2(ii), rL2, se(ii));
        row_idx = row_idx + 1;
        rows{row_idx} = {'corner_symmetry', sprintf('%s_M%d', cmode, m), ...
                         2, m, m, 1.0, 1.0, cmode, eI(ii), e2(ii), se(ii), rInf, rL2};
    end
    sym_summary.(cmode) = struct('Linf_M80', eI(end), 'L2_M80', e2(end), 'sym_M80', se(end));
end

%% 3. Higher-order exploration: k = 4 with the same single-ring BC strategy
M_k4 = [10, 20, 40, 80];
eI4 = zeros(4, 1); e24 = zeros(4, 1);
fprintf('\n=== Experiment 3C: Higher-Order Exploration (k = 4, single-ring BC) ===\n');
for ii = 1:4
    m = M_k4(ii);
    [U, Ue, ~, ~, ~, dx, dy] = solve_biharmonic(4, m, m);
    e = U - Ue;
    eI4(ii) = max(abs(e));
    e24(ii) = sqrt(sum(e.^2) * dx * dy);
    rInf = NaN; rL2 = NaN;
    if ii > 1
        rInf = log(eI4(ii-1)/eI4(ii)) / log(2);
        rL2  = log(e24(ii-1)/e24(ii)) / log(2);
    end
    fprintf('  k=4  M=%2d  L_inf=%.3e (rate %5.2f)  L_2=%.3e (rate %5.2f)\n', ...
            m, eI4(ii), rInf, e24(ii), rL2);
    row_idx = row_idx + 1;
    rows{row_idx} = {'higher_order_k4', sprintf('k4_M%d', m), ...
                     4, m, m, 1.0, 1.0, 'x_first', eI4(ii), e24(ii), NaN, rInf, rL2};
end
rInf_k4_fine = log(eI4(end-1)/eI4(end)) / log(2);
rL2_k4_fine  = log(e24(end-1)/e24(end)) / log(2);

%% Export CSV
csv_path = fullfile(resdir, 'exp3_stress.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'test,label,k,m,n,Lx,Ly,corner_mode,L_inf,L_2,sym_err,rate_Linf,rate_L2\n');
for q = 1:numel(rows)
    r = rows{q};
    fprintf(fid, '%s,%s,%d,%d,%d,%.4g,%.4g,%s,%.10e,%.10e,%.6e,%.6f,%.6f\n', ...
            r{1}, r{2}, r{3}, r{4}, r{5}, r{6}, r{7}, r{8}, ...
            r{9}, r{10}, r{11}, r{12}, r{13});
end
fclose(fid);

%% Export JSON summary
json_path = fullfile(resdir, 'exp3_summary.json');
fid = fopen(json_path, 'w');
fprintf(fid, '{\n');
fprintf(fid, '  "rect_2x1_rate_Linf_finest": %.6f,\n', log(eInf_r(3)/eInf_r(4))/log(2));
fprintf(fid, '  "rect_2x1_rate_L2_finest": %.6f,\n',   log(eL2_r(3)/eL2_r(4))/log(2));
fprintf(fid, '  "corner_x_first_sym_M80": %.6e,\n',    sym_summary.x_first.sym_M80);
fprintf(fid, '  "corner_average_sym_M80": %.6e,\n',    sym_summary.average.sym_M80);
fprintf(fid, '  "corner_x_first_Linf_M80": %.6e,\n',   sym_summary.x_first.Linf_M80);
fprintf(fid, '  "corner_average_Linf_M80": %.6e,\n',   sym_summary.average.Linf_M80);
fprintf(fid, '  "k4_Linf_M80": %.6e,\n',               eI4(end));
fprintf(fid, '  "k4_L2_M80": %.6e,\n',                 e24(end));
fprintf(fid, '  "k4_rate_Linf_40_80": %.6f,\n',        rInf_k4_fine);
fprintf(fid, '  "k4_rate_L2_40_80": %.6f\n',           rL2_k4_fine);
fprintf(fid, '}\n');
fclose(fid);

fprintf('\nSaved %s and %s\n', csv_path, json_path);
