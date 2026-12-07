function off = compute_terminal(sys, cfg, off)
%COMPUTE_TERMINAL  Per-agent terminal ingredients (THEORY.md Section 4.5).
%   Terminal gain/cost reuse the tube metric: K_i^f = K_i, P_i from the DARE
%   (off.K, off.P). The terminal set X_i^f is the maximal robustly invariant
%   polytope under the drifted nominal terminal dynamics
%       z^+ in A_i^f z (+) D_z,   D_z = B(eps_z 1),
%   inside the tightened terminal admissibility set (T3). Conditions:
%     T1 (cost identity) holds by the DARE (checked).
%     T2 (A_f X_f (+) D_z subseteq X_f) holds by construction (maximal RPI).
%     T3 (admissibility) holds because X_f is computed inside the T3 set.
%   The drift D_z absorbs the per-step plan movement, including the bounded
%   coupling change (SG3, checked in compute_constants): this is the
%   distributed terminal invariance condition.
M = sys.M; n = sys.n; N = cfg.ctrl.N; ez = cfg.ctrl.eps_z;
off.Kf = cell(1,M); off.Xf = cell(1,M); off.xf_radius = cell(1,M);
Dz = sets.Box(zeros(n,1), ez*ones(n,1));

for i = 1:M
    off.Kf{i} = off.K{i};                 % terminal controller = prestabilizing gain
    Af = off.Af{i};
    % T1 check: Af' P Af - P = -(Q + Kf' R Kf)
    P = off.P{i}; Q = sys.Q{i}; R = sys.R{i}; Kf = off.Kf{i};
    t1 = norm((Af'*P*Af - P) + (Q + Kf'*R*Kf), 'fro');
    assert(t1 < 1e-6, 'compute_terminal: T1 DARE identity residual %.2e (agent %d)', t1, i);

    % T3 admissibility set C_i = { z : |z| <= xtight , |Kf z| <= utight }
    xtight = sys.X{i}.r - off.sX{i} - off.gam{i}(:,N+1);              % x_max - sX - gamma_i(N)
    utight = sys.U{i}.r - off.sU{i} - off.gamv{i}(:,N) ...           % gamma_v,i(N-1)
             - abs(off.K{i})*off.fdev{i}(:,N);                       % - |K| f_i(N-1)
    assert(all(xtight > 0), 'compute_terminal: empty state-admissible terminal box (agent %d). Constraints too tight vs tube.', i);
    assert(all(utight > 0), 'compute_terminal: empty input-admissible terminal set (agent %d).', i);
    Hc = [eye(n); -eye(n); off.Kf{i}; -off.Kf{i}];
    kc = [xtight; xtight; utight; utight];

    % maximal robust invariant set under z^+ in Af z (+) Dz within {Hc z <= kc}
    [H, k] = max_robust_invariant(Hc, kc, Af, Dz, 60);
    off.Xf{i} = sets.HPoly(H, k);
    % report an inscribed box radius for diagnostics
    bx = off.Xf{i}.outerBox();
    off.xf_radius{i} = bx.r;
    % verify T2 directly: Af Xf (+) Dz subseteq Xf
    res = 0;
    for l = 1:size(H,1)
        hl = H(l,:)';
        res = max(res, util.supp_poly(H,k, Af'*hl) + Dz.support(hl) - k(l));
    end
    assert(res < 1e-6, 'compute_terminal: T2 invariance residual %.2e (agent %d)', res, i);
    % nonempty (contains a neighborhood of origin)
    [okc, msg] = off.Xf{i}.isErrFree();
    assert(okc, 'compute_terminal: terminal set empty (agent %d): %s', i, msg);
end
fprintf('  [terminal] T1/T2/T3 verified for all %d agents; Xf computed as maximal RPI-under-drift.\n', M);
end

% ===================================================================
function [H, k] = max_robust_invariant(H0, k0, A, Dw, maxit)
%MAX_ROBUST_INVARIANT  Maximal robust invariant set of x^+ = A x + w, w in Dw,
%   inside {H0 x <= k0}: iterate  Omega_{m+1} = Omega_m cap Pre(Omega_m),
%   Pre(Omega) = { x : A x (+) Dw subseteq Omega }
%            = { x : H_Omega A x <= k_Omega - h_Dw(H_Omega rows) }.
%   Stops when the new constraints are redundant (set unchanged). 2D fast path
%   for support via util.supp_poly.
H = H0; k = k0;
for it = 1:maxit
    % bail out early if the set has become empty (Chebyshev radius <= 0)
    [ne, ~] = sets.HPoly(H,k).isErrFree();
    if ~ne
        error('compute_terminal:empty', ...
            'terminal set became empty during iteration (eps_z too large vs contraction).');
    end
    % candidate new constraints from current set propagated back one step
    hw = zeros(size(H,1),1);
    for l = 1:size(H,1), hw(l) = Dw.support(H(l,:)'); end
    Hn = H * A;
    kn = k - hw;
    % keep only non-redundant new rows (those that cut the current set)
    add = false(size(Hn,1),1);
    for l = 1:size(Hn,1)
        s = util.supp_poly(H, k, Hn(l,:)');
        if s > kn(l) + 1e-9, add(l) = true; end
    end
    if ~any(add), break; end
    H = [H; Hn(add,:)]; k = [k; kn(add)]; %#ok<AGROW>
    [H, k] = prune_redundant(H, k);
end
[H, k] = prune_redundant(H, k);
end

function [H, k] = prune_redundant(H, k)
% remove redundant halfspaces (those whose support equals their bound) and
% normalize rows; 2D support via util.supp_poly.
m = size(H,1); keep = true(m,1);
% normalize
nrm = vecnorm(H,2,2); H = H./nrm; k = k./nrm;
for l = 1:m
    if ~keep(l), continue; end
    idx = keep; idx(l) = false;
    if ~any(idx), continue; end
    s = util.supp_poly(H(idx,:), k(idx), H(l,:)');
    if s <= k(l) + 1e-9, keep(l) = false; end   % row l is redundant
end
H = H(keep,:); k = k(keep);
end
