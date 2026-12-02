%EXP2_PHYSICS_PLATES  Physical & transcendental clamped-plate benchmarks.
%
%   Tests solve_biharmonic beyond the paper's polynomial:
%     1. Timoshenko uniformly loaded clamped square plate (f = 1),
%        benchmarked against Timoshenko & Woinowsky-Krieger (1959)
%        exact center deflection u_max = 0.001265319087.
%     2. Non-polynomial MMS: u(x,y) = sin^2(pi*x) * sin^2(pi*y).
%     3. Localized off-center "thumb press" Gaussian load, plus discrete
%        bending-moment proxy M_bend = -lap2D * u.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_mole();

resdir = fullfile(root, 'results');
if ~exist(resdir, 'dir'), mkdir(resdir); end

k = 2;
Mlist = [10, 20, 40, 80, 160];
N = numel(Mlist);
u_timo_exact = 0.001265319087;  % Classical series solution (Timoshenko 1959)

%% 1. Timoshenko Uniform Pressure Plate (f = 1)
f_unif = @(X, Y) ones(size(X));
timo_umax = zeros(N, 1);
timo_err  = zeros(N, 1);
h_list    = 1 ./ Mlist(:);

fprintf('=== Experiment 2A: Timoshenko Uniformly Loaded Clamped Plate (f = 1) ===\n');
fprintf('   M      h       u_max(num)      u_max(ref)     |err|       rel_err(%%)\n');
fprintf('-------------------------------------------------------------------------\n');
for ii = 1:N
    m = Mlist(ii);
    [U, ~, ~, ~, ~, ~, ~, XS, YS] = solve_biharmonic(k, m, m, f_unif);
    % Evaluate at center (0.5, 0.5) via bilinear/grid peak (exact node if m is odd,
    % or 4-cell average around (0.5, 0.5) for even m)
    Umat = reshape(U, size(XS));
    mid = m/2 + 1;  % for even m, nodes mid and mid+1 sit at 0.5 - h/2 and 0.5 + h/2
    u_center = 0.25 * (Umat(mid, mid) + Umat(mid+1, mid) + ...
                       Umat(mid, mid+1) + Umat(mid+1, mid+1));
    timo_umax(ii) = u_center;
    timo_err(ii)  = abs(u_center - u_timo_exact);
    fprintf('%4d  %7.4f   %.9f   %.9f   %.3e    %.4f%%\n', ...
            m, h_list(ii), u_center, u_timo_exact, timo_err(ii), 100*timo_err(ii)/u_timo_exact);
end
timo_rate = [NaN; log(timo_err(1:end-1) ./ timo_err(2:end)) ./ log(h_list(1:end-1) ./ h_list(2:end))];

%% 2. Non-Polynomial MMS: u(x,y) = sin^2(pi*x) sin^2(pi*y)
u_sin = @(X, Y) sin(pi*X).^2 .* sin(pi*Y).^2;
f_sin = @(X, Y) 4*pi^4 * (4*cos(2*pi*X).*cos(2*pi*Y) - cos(2*pi*X) - cos(2*pi*Y));
sin_Linf = zeros(N, 1);
sin_L2   = zeros(N, 1);

fprintf('\n=== Experiment 2B: Non-Polynomial MMS u = sin^2(pi x) sin^2(pi y) ===\n');
fprintf('   M      h         L_inf        L_2        rate_Linf  rate_L2\n');
fprintf('---------------------------------------------------------------\n');
for ii = 1:N
    m = Mlist(ii);
    [U, Ue, ~, ~, ~, dx, dy] = solve_biharmonic(k, m, m, f_sin, u_sin);
    e = U - Ue;
    sin_Linf(ii) = max(abs(e));
    sin_L2(ii)   = sqrt(sum(e.^2) * dx * dy);
end
sin_rInf = [NaN; log(sin_Linf(1:end-1) ./ sin_Linf(2:end)) ./ log(h_list(1:end-1) ./ h_list(2:end))];
sin_rL2  = [NaN; log(sin_L2(1:end-1)   ./ sin_L2(2:end))   ./ log(h_list(1:end-1) ./ h_list(2:end))];
for ii = 1:N
    fprintf('%4d  %7.4f  %9.3e   %9.3e    %6.2f     %6.2f\n', ...
            Mlist(ii), h_list(ii), sin_Linf(ii), sin_L2(ii), sin_rInf(ii), sin_rL2(ii));
end

%% 3. High-resolution fields (M = 100 and M = 50) for gallery & interactive explorer
M_hi = 100;
dx_hi = 1 / M_hi;
L2D_hi = lap2D(k, M_hi, dx_hi, M_hi, dx_hi);

% (a) Paper MMS
[U_paper, ~, ~, ~, ~, ~, ~, XS, YS] = solve_biharmonic(k, M_hi, M_hi);
Lap_paper = -L2D_hi * U_paper;

% (b) Timoshenko uniform load
[U_timo, ~] = solve_biharmonic(k, M_hi, M_hi, f_unif);
Lap_timo = -L2D_hi * U_timo;

% (c) Non-polynomial sin^2 * sin^2
[U_sin_hi, U_sin_ex] = solve_biharmonic(k, M_hi, M_hi, f_sin, u_sin);

% (d) Off-center localized "thumb press" Gaussian load
f_gauss = @(X, Y) 100.0 * exp(-((X - 0.34).^2 + (Y - 0.66).^2) / (2 * 0.085^2));
[U_gauss, ~] = solve_biharmonic(k, M_hi, M_hi, f_gauss);
Lap_gauss = -L2D_hi * U_gauss;
F_gauss   = f_gauss(XS(:), YS(:));

% Also M = 50 versions for lightweight browser explorer
M_web = 50;
[U_timo_50,  ~, ~, ~, ~, ~, ~, XS50, YS50] = solve_biharmonic(k, M_web, M_web, f_unif);
[U_gauss_50, ~] = solve_biharmonic(k, M_web, M_web, f_gauss);
[U_sin_50, U_sin_ex_50] = solve_biharmonic(k, M_web, M_web, f_sin, u_sin);

%% Export CSV
csv_path = fullfile(resdir, 'exp2_physics.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'case,M,h,metric_val,ref_val,err_Linf,err_L2,rate_Linf,rate_L2\n');
for ii = 1:N
    fprintf(fid, 'timoshenko_uniform,%d,%.10g,%.10e,%.10e,%.10e,NaN,%.6f,NaN\n', ...
            Mlist(ii), h_list(ii), timo_umax(ii), u_timo_exact, timo_err(ii), timo_rate(ii));
end
for ii = 1:N
    fprintf(fid, 'sin2_mms,%d,%.10g,%.10e,1.0,%.10e,%.10e,%.6f,%.6f\n', ...
            Mlist(ii), h_list(ii), max(sin_Linf(ii)), sin_Linf(ii), sin_L2(ii), sin_rInf(ii), sin_rL2(ii));
end
fclose(fid);

%% Export fields (-v7)
fields = struct();
fields.xS_100        = XS(:, 1);
fields.yS_100        = YS(1, :)';
fields.U_paper_100   = reshape(U_paper,   size(XS));
fields.Lap_paper_100 = reshape(Lap_paper, size(XS));
fields.U_timo_100    = reshape(U_timo,    size(XS));
fields.Lap_timo_100  = reshape(Lap_timo,  size(XS));
fields.U_sin_100     = reshape(U_sin_hi,  size(XS));
fields.U_sin_ex_100  = reshape(U_sin_ex,  size(XS));
fields.U_gauss_100   = reshape(U_gauss,   size(XS));
fields.Lap_gauss_100 = reshape(Lap_gauss, size(XS));
fields.F_gauss_100   = reshape(F_gauss,   size(XS));

fields.xS_50         = XS50(:, 1);
fields.U_timo_50     = reshape(U_timo_50,   size(XS50));
fields.U_gauss_50    = reshape(U_gauss_50,  size(XS50));
fields.U_sin_50      = reshape(U_sin_50,    size(XS50));
fields.U_sin_ex_50   = reshape(U_sin_ex_50, size(XS50));

mat_path = fullfile(resdir, 'exp2_fields.mat');
save(mat_path, '-struct', 'fields', '-v7');
fprintf('\nSaved %s and %s\n', csv_path, mat_path);
