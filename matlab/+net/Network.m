classdef Network < handle
    %NETWORK  Seedable simulator of the four communication imperfections.
    %   Models, between agents, time-stamped messaging subject to:
    %     N1 bounded delay (<= tau_bar), N2 bounded consecutive dropouts
    %     (<= d_bar per link), N3 asynchronous schedule (each agent transmits
    %     at least once per T_bar steps), N4 uniform quantization (delta).
    %   Two modes: 'stochastic' (random within bounds) and 'adversarial'
    %   (always worst case: sparsest schedule, max consecutive dropouts, max
    %   delay, aligned to maximize information age).
    %
    %   Each message j->i carries the quantized plan z_j(.|s) and the quantized
    %   recent state history of j, stamped with its send time s. Receivers keep
    %   the freshest delivered message per neighbor. Age and saturation are
    %   logged; max observed age must never exceed the proven bound a_bar.

    properties
        sys; cfg; off; mode; Tsim; a_bar; Lh; delta
        tx          % tx{j}: 1 x (Tsim+1) logical transmit schedule
        drop        % drop{i,j}: per-time logical, message j sent at s dropped to i
        delay       % delay{i,j}: per-time delay of message sent at s
        buf         % buf{i,j}: struct(stamp, qplan [n x N+1], qhist [n x Lh])
        inflight    % inflight{i,j}: list of (arrive, stamp, qplan, qhist)
        hrec        % hrec{i,j}: containers.Map time s -> quantized x_j(s) (accumulated
                    %            across ALL delivered messages, so identification never
                    %            loses a tuple when a fresher message arrives)
        age_log     % max age seen per link over the run
        age_samples % all per-step per-link ages (for the age distribution figure)
        nas
        sat_count
        qrange      % qrange{j}: per-agent plan/state quantization range (n x 1)
    end

    methods
        function obj = Network(sys, cfg, off, mode, seed, Tsim, x0)
            if nargin < 7, x0 = sys.x0; end
            obj.sys = sys; obj.cfg = cfg; obj.off = off; obj.mode = mode;
            obj.Tsim = Tsim; obj.a_bar = off.a_bar; obj.delta = cfg.net.delta;
            obj.Lh = (cfg.net.d_bar + 1) * cfg.net.T_bar;     % state-history window
            M = sys.M;
            obj.buf = cell(M, M); obj.inflight = cell(M, M); obj.hrec = cell(M, M);
            emptymsg = struct('arrive', {}, 'stamp', {}, 'qplan', {}, 'qhist', {});
            for a = 1:M, for b = 1:M, obj.inflight{a,b} = emptymsg; end, end
            obj.age_log = zeros(M, M); obj.sat_count = 0;
            obj.age_samples = zeros(1, (Tsim+1)*nnz(sys.adj)); obj.nas = 0;
            obj.qrange = cell(1, M);
            for j = 1:M
                obj.qrange{j} = off.Mf(j) * sys.X{j}.r + 5*cfg.net.delta;  % covers extended plan
            end
            rs = RandStream('mt19937ar', 'Seed', seed);
            obj.gen_schedules(rs);
            % A5 handshake: every link starts with a reliable stamp-0 message
            % carrying the true initial state (quantized) as both the constant
            % initial reference plan and the newest history entry.
            for i = 1:M
                for j = sys.neigh{i}
                    xj0 = util.quantize(x0{j}, cfg.net.delta, sys.X{j}.r + 5*cfg.net.delta);
                    qh = zeros(sys.n, obj.Lh); qh(:, end) = xj0;
                    obj.buf{i,j} = struct('stamp', 0, ...
                        'qplan', repmat(xj0, 1, cfg.ctrl.N+1), ...
                        'qhist', qh);
                    obj.hrec{i,j} = containers.Map('KeyType','double','ValueType','any');
                    obj.hrec{i,j}(0) = xj0;        % handshake seeds x_j(0)
                end
            end
        end

        function gen_schedules(obj, rs)
            M = obj.sys.M; T = obj.Tsim; Tb = obj.cfg.net.T_bar;
            db = obj.cfg.net.d_bar; tb = obj.cfg.net.tau_bar;
            obj.tx = cell(1, M);
            for j = 1:M
                s = false(1, T+1);
                if strcmp(obj.mode, 'adversarial')
                    s(1:Tb:end) = true;                 % sparsest: period T_bar
                else
                    % random: guarantee a transmit in every window of length Tb
                    last = -inf;
                    for t = 0:T
                        force = (t - last) >= Tb;
                        if force || rand(rs) < 0.5
                            s(t+1) = true; last = t;
                        end
                    end
                    s(1) = true;
                end
                obj.tx{j} = s;
            end
            obj.drop = cell(M, M); obj.delay = cell(M, M);
            for i = 1:M
                for j = obj.sys.neigh{i}
                    txt = find(obj.tx{j}) - 1;          % transmit times of j
                    dp = false(1, T+1); dl = zeros(1, T+1);
                    cons = 0;
                    for q = 1:numel(txt)
                        s = txt(q);
                        if strcmp(obj.mode, 'adversarial')
                            % drop d_bar of every (d_bar+1) transmissions, max delay
                            do_drop = (cons < db);
                            dl(s+1) = tb;
                        else
                            do_drop = (cons < db) && (rand(rs) < 0.4);
                            dl(s+1) = randi(rs, [0, tb]);
                        end
                        if do_drop, dp(s+1) = true; cons = cons + 1;
                        else, cons = 0; end
                    end
                    obj.drop{i,j} = dp; obj.delay{i,j} = dl;
                end
            end
        end

        function broadcast(obj, t, plans, xhist)
            %BROADCAST  At time t, each scheduled agent j sends a message to its
            %   neighbors (quantized plan + quantized state history), enqueued
            %   with this link's delay if not dropped.
            for j = 1:obj.sys.M
                if ~obj.tx{j}(t+1), continue; end
                qp = util.quantize(plans{j}.zfull, obj.delta, obj.qrange{j});  % n x (N+1)
                qh = util.quantize(xhist{j}, obj.delta, obj.sys.X{j}.r + 5*obj.delta);
                for i = 1:obj.sys.M
                    if obj.sys.adj(i, j) == 0, continue; end
                    if obj.drop{i,j}(t+1), continue; end
                    arr = t + obj.delay{i,j}(t+1);
                    obj.inflight{i,j}(end+1) = struct('arrive', arr, 'stamp', t, ...
                        'qplan', qp, 'qhist', qh); %#ok<AGROW>
                end
            end
        end

        function ingest(obj, t)
            %INGEST  Deliver all in-flight messages that have arrived by t: keep the
            %   freshest (max stamp) per link for plan reconstruction, and merge EVERY
            %   delivered message's state-history window into the accumulated record
            %   hrec (so identification never loses x_j(s) when a fresher message
            %   arrives). Log per-link age and append it to the age-sample stream.
            for i = 1:obj.sys.M
                for j = obj.sys.neigh{i}
                    L = obj.inflight{i,j};
                    keep = true(1, numel(L));
                    for q = 1:numel(L)
                        if L(q).arrive <= t
                            if L(q).stamp > obj.buf{i,j}.stamp
                                obj.buf{i,j} = struct('stamp', L(q).stamp, ...
                                    'qplan', L(q).qplan, 'qhist', L(q).qhist);
                            end
                            % merge this message's history window into hrec
                            base = L(q).stamp - obj.Lh + 1;
                            for c = 1:obj.Lh
                                s = base + c - 1;
                                if s >= 0 && ~isKey(obj.hrec{i,j}, s)
                                    obj.hrec{i,j}(s) = L(q).qhist(:, c);
                                end
                            end
                            keep(q) = false;
                        end
                    end
                    obj.inflight{i,j} = L(keep);
                    a = t - obj.buf{i,j}.stamp;
                    obj.age_log(i,j) = max(obj.age_log(i,j), a);
                    obj.nas = obj.nas + 1; obj.age_samples(obj.nas) = a;
                end
            end
        end

        function zr = recon_plan(obj, i, j, t)
            %RECON_PLAN  Agent i reconstructs neighbor j's plan z_j(k|t) for the
            %   prediction indices k=0..N at absolute times t..t+N, using the
            %   freshest message (stamp s) and the public terminal extension A_f.
            N = obj.cfg.ctrl.N; n = obj.sys.n;
            b = obj.buf{i,j}; s = b.stamp; qp = b.qplan;     % qp(:,k+1)=q(z_j(k|s)), k=0..N
            Af = obj.off.Af{j};
            zr = zeros(n, N+1);
            for k = 0:N
                tau = t + k;                 % absolute time wanted
                kk = tau - s;                % index into j's plan from stamp s
                if kk <= N
                    zr(:, k+1) = qp(:, kk+1);
                else
                    zr(:, k+1) = Af^(kk - N) * qp(:, N+1);   % terminal extension
                end
            end
        end

        function [xq, ok] = recon_xhist(obj, i, j, s)
            %RECON_XHIST  Quantized state x_j(s) from the accumulated history record
            %   (any delivered message whose window covered s); else ok=false.
            if isKey(obj.hrec{i,j}, s)
                xq = obj.hrec{i,j}(s); ok = true;
            else
                xq = []; ok = false;
            end
        end

        function a = max_age(obj)
            a = max(obj.age_log(:));
        end

        function s = ages(obj)
            %AGES  All per-step per-link information ages observed over the run.
            s = obj.age_samples(1:obj.nas);
        end
    end
end
