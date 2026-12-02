function [U_num, U_exact, A_FF, BN, idx_dir, dx, dy, XS, YS, info] = ...
         solve_biharmonic(k, m, n, f_handle, u_handle, opts)
%SOLVE_BIHARMONIC  Clamped-plate biharmonic solver using MOLE mimetic operators.
%
%   [U_num, U_exact, A_FF, BN, idx_dir, dx, dy, XS, YS, info] = ...
%       SOLVE_BIHARMONIC(k, m, n)
%   [U_num, U_exact, A_FF, BN, idx_dir, dx, dy, XS, YS, info] = ...
%       SOLVE_BIHARMONIC(k, m, n, f_handle, u_handle, opts)
%
%   Solves  bilaplacian(u) = f  on [0, Lx] x [0, Ly] with clamped boundary
%   conditions  u = 0  and  du/dn = 0  on the boundary.
%
%   Inputs
%     k         mimetic order of accuracy (paper uses k = 2)
%     m, n      number of cells in x and y
%     f_handle  (optional) forcing function @(X, Y). Defaults to the paper's
%               manufactured forcing for u = x^4 (x-1)^2 y^4 (y-1)^2.
%     u_handle  (optional) exact solution @(X, Y) for verification. Empty []
%               when solving a problem without a closed-form solution.
%     opts      (optional) struct with fields:
%                 Lx, Ly       domain lengths (default 1, 1)
%                 corner_mode  'x_first' (default, matches CSRCR2026-13) or
%                              'average' (symmetrized Neumann at inner corners)
%
%   Outputs
%     U_num    numerical solution on all (m+2)(n+2) staggered scalar nodes
%     U_exact  exact solution on the same nodes (or [] if u_handle is empty)
%     A_FF     reduced system matrix after the boundary-condition strategy
%     BN       robinBC2D operator with a = 0, b = 1 (pure Neumann)
%     idx_dir  linear indices of the eliminated Dirichlet (outer-ring) nodes
%     dx, dy   grid spacing
%     XS, YS   (m+2) x (n+2) ndgrid of staggered scalar nodes matching MOLE
%     info     struct with timing, sparsity, and linear residual diagnostics
%
%   Boundary-condition strategy (Section 3.3 of CSRCR2026-13):
%     1. Inner-ring rows of A = L2D*L2D are overwritten with the mimetic
%        Neumann rows from robinBC2D (du/dn = 0).
%     2. Outer-ring (Dirichlet, u = 0) rows and columns are eliminated by
%        algebraic substructuring, giving the reduced system A_FF u_F = f_F.
%
%   Requires the MOLE library on the path (see setup_mole.m).

    if nargin < 4 || isempty(f_handle)
        f_handle = @(X, Y) ...
            24*(1 - 10*X + 15*X.^2).*(1 - Y).^2.*Y.^4 ...
          + 24*(1 - X).^2.*X.^4.*(1 - 10*Y + 15*Y.^2) ...
          +  8*X.^2.*(6 - 20*X + 15*X.^2).*Y.^2.*(6 - 20*Y + 15*Y.^2);
        if nargin < 5
            u_handle = @(X, Y) X.^4 .* (X - 1).^2 .* Y.^4 .* (Y - 1).^2;
        end
    elseif nargin < 5
        u_handle = [];
    end

    Lx = 1.0;
    Ly = 1.0;
    corner_mode = 'x_first';
    if nargin >= 6 && isstruct(opts)
        if isfield(opts, 'Lx'), Lx = opts.Lx; end
        if isfield(opts, 'Ly'), Ly = opts.Ly; end
        if isfield(opts, 'corner_mode'), corner_mode = opts.corner_mode; end
    end

    t_asm = tic;
    dx = Lx / m;
    dy = Ly / n;
    xS = [0, dx/2:dx:Lx - dx/2, Lx];
    yS = [0, dy/2:dy:Ly - dy/2, Ly];

    % MOLE's 2D operators (lap2D, robinBC2D) index scalar nodes with x varying
    % fastest: size (m+2) x (n+2), which matches ndgrid(xS, yS).
    [XS, YS] = ndgrid(xS, yS);
    Xv = XS(:);
    Yv = YS(:);
    nx = m + 2;
    ny = n + 2;
    Ns = nx * ny;

    % Operators from MOLE: discrete Laplacian -> bilaplacian, and robinBC2D
    % (a = 0, b = 1) for the pure Neumann condition
    L2D = lap2D(k, m, dx, n, dy);
    A   = L2D * L2D;
    BN  = robinBC2D(k, m, dx, n, dy, 0, 1);

    F = f_handle(Xv, Yv);
    if ~isempty(u_handle)
        U_exact = u_handle(Xv, Yv);
    else
        U_exact = [];
    end

    % Node classification in MOLE's (nx, ny) = (m+2, n+2) layout:
    % outer ring -> Dirichlet (u = 0), inner ring -> Neumann (du/dn = 0)
    is_dir = false(nx, ny);
    is_dir(1, :)  = true;  is_dir(nx, :) = true;
    is_dir(:, 1)  = true;  is_dir(:, ny) = true;

    is_neu = false(nx, ny);
    is_neu(2, :)    = true;  is_neu(nx-1, :) = true;
    is_neu(:, 2)    = true;  is_neu(:, ny-1) = true;
    is_neu(is_dir)  = false;          % outer boundary stays Dirichlet

    idx_dir  = find(is_dir(:));
    idx_neu  = find(is_neu(:));
    idx_keep = find(~is_dir(:));

    % Replace inner-ring rows with the Neumann rows of the adjacent boundary node
    % via a vectorized O(nnz) sparse selector: A_mod = D_int * A + P_neu * BN
    F_mod = F;
    F_mod(idx_neu) = 0;               % homogeneous Neumann
    [Iq, Jq] = ind2sub([nx, ny], idx_neu);
    n_neu = numel(idx_neu);
    pr = zeros(2 * n_neu, 1);
    pc = zeros(2 * n_neu, 1);
    pv = zeros(2 * n_neu, 1);
    ptr = 0;
    for q = 1:n_neu
        i = Iq(q);
        j = Jq(q);
        on_x = (i == 2) || (i == nx-1);
        on_y = (j == 2) || (j == ny-1);

        if strcmp(corner_mode, 'average') && on_x && on_y
            ib = 1; if i == nx-1, ib = nx; end
            jb = 1; if j == ny-1, jb = ny; end
            bdy_x = sub2ind([nx, ny], ib, j);
            bdy_y = sub2ind([nx, ny], i, jb);
            pr(ptr+1:ptr+2) = idx_neu(q);
            pc(ptr+1:ptr+2) = [bdy_x; bdy_y];
            pv(ptr+1:ptr+2) = 0.5;
            ptr = ptr + 2;
        else
            % Default ('x_first'): matches the original paper's precedence
            if     i == 2,    ib = 1;  jb = j;
            elseif i == nx-1, ib = nx; jb = j;
            elseif j == 2,    ib = i;  jb = 1;
            elseif j == ny-1, ib = i;  jb = ny;
            end
            bdy = sub2ind([nx, ny], ib, jb);
            ptr = ptr + 1;
            pr(ptr) = idx_neu(q);
            pc(ptr) = bdy;
            pv(ptr) = 1.0;
        end
    end
    D_int = spdiags(double(~is_neu(:)), 0, Ns, Ns);
    P_neu = sparse(pr(1:ptr), pc(1:ptr), pv(1:ptr), Ns, Ns);
    A_mod = D_int * A + P_neu * BN;

    % Eliminate the Dirichlet nodes and form the reduced sparse system
    A_FF = A_mod(idx_keep, idx_keep);
    F_kp = F_mod(idx_keep);
    assembly_time = toc(t_asm);

    % Sparse direct solve
    t_sol = tic;
    U_kp = A_FF \ F_kp;
    solve_time = toc(t_sol);

    % Rebuild the full solution vector with zeros at the Dirichlet nodes
    U_num           = zeros(Ns, 1);
    U_num(idx_keep) = U_kp;

    % Diagnostics
    rhs_norm = norm(F_kp);
    if rhs_norm > 0
        rel_res = norm(A_FF * U_kp - F_kp) / rhs_norm;
    else
        rel_res = norm(A_FF * U_kp - F_kp);
    end

    info = struct( ...
        'assembly_time', assembly_time, ...
        'solve_time',    solve_time, ...
        'nnz_A',         nnz(A), ...
        'nnz_A_mod',     nnz(A_mod), ...
        'nnz_AFF',       nnz(A_FF), ...
        'n_dof',         size(A_FF, 1), ...
        'rel_residual',  rel_res, ...
        'corner_mode',   corner_mode);
end
