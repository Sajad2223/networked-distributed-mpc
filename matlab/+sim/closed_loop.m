function out = closed_loop(sys, cfg, off, opts)
%CLOSED_LOOP  Synchronous closed-loop engine with the network and learning in
%   the loop (THEORY.md Section 7 timeline). Variants via opts.variant:
%     'B4' proposed full (robust tube + learning), 'B2' learning disabled,
%     'B3' certainty-equivalence (no robust tightening; may violate).
%   opts fields: mode ('stochastic'|'adversarial'), p_sweeps, seed, variant.
%   Returns a log struct with per-step cost, violations, tube/promise residuals,
%   feasibility, identifier volumes, and the max observed information age.
M = sys.M; n = sys.n; m = sys.m; N = cfg.ctrl.N; T = cfg.ctrl.T_sim;
w = cfg.ctrl.jacobi_w; p = opts.p_sweeps;
robust = ~strcmp(opts.variant, 'B3');
learn  = strcmp(opts.variant, 'B4');

% offline ingredients, optionally stripped of robust margins for B3
o = off;
if ~robust
    for i = 1:M
        o.sX{i} = zeros(n,1); o.sU{i} = zeros(m,1);
        o.gam{i} = zeros(n, N+1); o.gamv{i} = zeros(m, N+1);
        o.HE{i} = [eye(n);-eye(n)]; o.psiE{i} = 1e-6*ones(2*n,1);  % ~no tube
    end
end

nw = net.Network(sys, cfg, o, opts.mode, opts.seed, T, sys.x0);
ids = cell(1,M); o.theta_a = cell(1,M);
cfgi = cfg; cfgi.id.enabled = learn;
for i = 1:M, ids{i} = id.Identifier(sys, i, cfgi, o); o.theta_a{i} = ids{i}.theta_a; end

x = sys.x0(:)';                                  % cell row
xrec = cell(1,M); urec = cell(1,M); xhistbuf = cell(1,M);
for i=1:M, xrec{i}=zeros(n,T+2); urec{i}=zeros(m,T+1); xhistbuf{i}=zeros(n,nw.Lh); end
for i=1:M, xrec{i}(:,1)=x{i}; xhistbuf{i}(:,end)=x{i}; end
proc_s = zeros(1,M);                              % next regression time to process
zprev = cell(1,M); zprev(:) = {[]};
warm  = cell(1,M); warm(:) = {[]};

L.cost=zeros(1,T); L.viol=zeros(1,T); L.tube=zeros(1,T); L.promise=zeros(1,T);
L.infeas=false; L.feas_each=true(1,T);
L.z0rec = cell(1,M); for i=1:M, L.z0rec{i}=zeros(n,T); end
L.tvol = zeros(M, T);   % per-step log-volume of Theta_i(t) (uniform length)

for t = 0:T-1
    nw.ingest(t);

    % ---- identification: complete and process regression tuples s < t ----
    if learn
        for i = 1:M
            tuples = struct('xnext',{},'x',{},'u',{},'coup',{});
            s = proc_s(i);
            while s <= t-1
                coup = zeros(n,1); okall = true;
                for j = sys.neigh{i}
                    [xq, ok] = nw.recon_xhist(i, j, s);
                    if ~ok, okall = false; break; end
                    coup = coup + sys.Aij{i,j}*xq;
                end
                if ~okall, break; end             % wait until tuple completes (in order)
                tuples(end+1) = struct('xnext',xrec{i}(:,s+2),'x',xrec{i}(:,s+1), ...
                                       'u',urec{i}(:,s+1),'coup',coup); %#ok<AGROW>
                s = s + 1;
            end
            proc_s(i) = s;
            if ~isempty(tuples), ids{i}.update(tuples); end
            o.theta_a{i} = ids{i}.theta_a;
        end
    end

    % ---- frozen data: reconstruct neighbor plans -> coupling sequences ----
    Gfroz = cell(1,M);
    for i = 1:M
        g = zeros(N*n,1);
        for j = sys.neigh{i}
            zr = nw.recon_plan(i, j, t);          % n x (N+1)
            for k = 0:N-1, g(k*n+(1:n)) = g(k*n+(1:n)) + sys.Aij{i,j}*zr(:,k+1); end
        end
        Gfroz{i} = g;
    end

    % ---- build local QPs (fixed feasible set V_i(t)) and p=1 solve ----
    qp = cell(1,M); d = cell(1,M); plan = cell(1,M);
    for i = 1:M
        qp{i} = ctrl.local_qp(o, sys, cfg, i, x{i}, Gfroz{i}, zprev{i});
        [d{i}, plan{i}, fl] = ctrl.solve_qp(qp{i}, Gfroz{i}, warm{i}, cfg.ctrl.qp_opts);
        if fl <= 0, L.feas_each(t+1) = false; if robust, L.infeas = true; end, end
    end

    % ---- cooperative negotiation: block-coordinate descent on F_t (N5) ----
    % build the cooperative objective when sweeping (p>=2) or when F-logging is
    % requested (opts.log_F, used by E4/E6); skip otherwise for speed.
    if p >= 2 || (isfield(opts,'log_F') && opts.log_F)
    CO = ctrl.coop_qp(sys, cfg, qp);
    Ffun = @(dc) 0.5*dc'*CO.Hco*dc + CO.glin'*dc;
    L.Fsweep(t+1) = Ffun(cell2mat(d(:)));        % F_t at p=1 (pre-negotiation)
    for l = 2:p
        dnew = d;
        for i = 1:M
            Hii = full(CO.E(i)*CO.Hco*CO.E(i)');
            gi  = CO.E(i)*CO.glin;
            for j = 1:M       % all blocks (cross-Hessian has two-hop fill-in)
                if j == i, continue; end
                Hij = full(CO.E(i)*CO.Hco*CO.E(j)');
                if any(Hij(:)), gi = gi + Hij*d{j}; end
            end
            Hii = (Hii+Hii')/2;
            [ds,~,fl] = quadprog(Hii, gi, qp{i}.Ai, qp{i}.bi, [],[],[],[], d{i}, cfg.ctrl.qp_opts);
            if fl <= 0 || isempty(ds), ds = d{i}; end
            dnew{i} = (1-w)*d{i} + w*ds;       % relaxed Jacobi update
        end
        d = dnew;
    end
    L.Fcommit(t+1) = Ffun(cell2mat(d(:)));       % F_t after p sweeps
    for i = 1:M                                  % recompute committed plans
        Z = qp{i}.Sx*d{i} + qp{i}.Sg*qp{i}.Gfroz;
        plan{i}.zfull = reshape(Z, n, N+1);
        plan{i}.v = reshape(d{i}(n+1:end), m, N);
        plan{i}.z0 = d{i}(1:n); plan{i}.d = d{i};
    end
    end   % p >= 2

    % ---- monitors ----
    cst = 0;
    for i = 1:M
        e = x{i} - plan{i}.z0;
        % tube containment x - z0 in E_i
        L.tube(t+1) = max(L.tube(t+1), max(o.HE{i}*e - o.psiE{i}));
        % state/input constraint satisfaction of the realized closed loop
        u_i = plan{i}.v(:,1) + o.K{i}*e;
        L.viol(t+1) = max([L.viol(t+1); abs(x{i})-sys.X{i}.r; abs(u_i)-sys.U{i}.r]);
        % promise: |z(k|t) - z(k+1|t-1)| <= eps_z
        if ~isempty(zprev{i})
            pr = max(max(abs(plan{i}.zfull(:,1:N) - zprev{i}(:,2:N+1)))) - cfg.ctrl.eps_z;
            L.promise(t+1) = max(L.promise(t+1), pr);
        end
        urec{i}(:,t+1) = u_i;
        L.z0rec{i}(:,t+1) = plan{i}.z0;
        L.tvol(i,t+1) = sum(log(max(ids{i}.h(1:ids{i}.q)+ids{i}.h(ids{i}.q+1:end), realmin)));
        cst = cst + x{i}'*sys.Q{i}*x{i} + u_i'*sys.R{i}*u_i;
    end
    L.cost(t+1) = cst;

    % ---- broadcast (plan + state history) ----
    pnet = cell(1,M);
    for i=1:M, pnet{i}.zfull = plan{i}.zfull; end
    xh = cell(1,M); for i=1:M, xh{i} = xhistbuf{i}; end
    nw.broadcast(t, pnet, xh);

    % ---- step true dynamics (snapshot state so coupling uses x_j(t), not x_j(t+1)) ----
    rs = RandStream('mt19937ar','Seed', opts.seed*100003 + t);
    xold = x;
    for i = 1:M
        [A,B] = util.model_eval(sys, i, sys.theta_true{i});
        wn = (2*rand(rs,n,1)-1).*sys.W{i}.r;
        xnext = A*xold{i} + B*urec{i}(:,t+1) + wn;
        for j = sys.neigh{i}, xnext = xnext + sys.Aij{i,j}*xold{j}; end
        x{i} = xnext;
        xrec{i}(:,t+2) = xnext;
        xhistbuf{i} = [xhistbuf{i}(:,2:end), xnext];
    end
    zprev = cellfun(@(pl) pl.zfull, plan, 'uni', 0);
    warm  = d;
end

L.max_age = nw.max_age();
L.age_dist = nw.ages();      % full per-step per-link age distribution (for F2)
L.theta_vol = cellfun(@(o2) o2.vol_log, ids, 'uni', 0);
L.theta_diam_final = cellfun(@(o2) o2.diam(), ids);
L.pe_min = min(cellfun(@(o2) o2.pe_min, ids));
L.Jcl = sum(L.cost);
L.xrec = xrec;
L.variant = opts.variant; L.mode = opts.mode; L.p = p; L.seed = opts.seed;
out = L;
end
