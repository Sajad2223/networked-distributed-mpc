classdef Identifier < handle
    %IDENTIFIER  Fixed-complexity set-membership identification for one agent
    %   through the corrupted network (THEORY.md Section 5). Maintains the
    %   non-falsified polytope Theta_i(t) = { theta : H_Theta theta <= h } with
    %   FIXED normals H_Theta (the 2q box directions) and offsets updated from a
    %   sliding buffer of the last S_w completed regression tuples. Guarantees
    %   theta* in Theta_i(t) for all t (asserted) and Theta_i(t) nested.
    %   The active parameter theta_a (used by the controller for the nominal
    %   model only) is the trust-region-limited projection of its predecessor
    %   onto Theta_i(t).

    properties
        sys; i; q; HTheta; h; theta_a; theta_star; nu; Sw; buffer; rid; enabled
        vol_log; pe_min
    end

    methods
        function obj = Identifier(sys, i, cfg, off)
            obj.sys = sys; obj.i = i; obj.q = sys.q(i);
            obj.enabled = cfg.id.enabled;
            obj.nu = cfg.ctrl.nu; obj.Sw = cfg.id.window;
            obj.theta_star = sys.theta_true{i}(:);
            % fixed normals: +/- box directions in theta-space
            obj.HTheta = [eye(obj.q); -eye(obj.q)];
            eta = sys.Theta0{i}.r(:);
            obj.h = [eta; eta];                 % Theta0 = {|theta| <= eta}
            obj.theta_a = zeros(obj.q, 1);      % theta_bar = center
            obj.buffer = {};
            % regression residual radius r_id = w_max + sum_j |A_ij| delta/2
            r = sys.W{i}.r(:);
            for j = sys.neigh{i}
                r = r + abs(sys.Aij{i,j}) * (cfg.net.delta/2) * ones(sys.n,1);
            end
            obj.rid = r;
            obj.vol_log = [];
            obj.pe_min = inf;     % min over full windows of lambda_min(sum Phi'Phi) (A8)
        end

        function update(obj, tuples)
            %UPDATE  Incorporate newly completed regression tuples (each a struct
            %   with fields xnext, x, u, coup = sum_j A_ij xhat_j(s)). Push into
            %   the sliding buffer and recompute the fixed-normal offsets by LP
            %   over Theta(t-1) intersect the buffered data sets.
            if ~obj.enabled
                obj.log_vol(); return;
            end
            for t = 1:numel(tuples)
                obj.buffer{end+1} = tuples(t);
            end
            if numel(obj.buffer) > obj.Sw
                obj.buffer = obj.buffer(end-obj.Sw+1:end);
            end
            % PE metric (A8): smallest eigenvalue of sum_s Phi(s)'Phi(s) over a
            % full window. Tracked, reported, never assumed.
            if numel(obj.buffer) == obj.Sw
                G = zeros(obj.q);
                for c = 1:numel(obj.buffer)
                    Phi = obj.regress(obj.buffer{c});
                    G = G + Phi'*Phi;
                end
                obj.pe_min = min(obj.pe_min, min(eig(G)));
            end
            % assemble buffered data inequalities: |b(s) - Phi(s) theta| <= rid
            % => [ Phi; -Phi ] theta <= [ rid + b ; rid - b ]   (per component pair)
            Hd = []; hd = [];
            for c = 1:numel(obj.buffer)
                tp = obj.buffer{c};
                [Phi, b] = obj.regress(tp);
                Hd = [Hd; Phi; -Phi]; %#ok<AGROW>
                hd = [hd; obj.rid + b; obj.rid - b]; %#ok<AGROW>
            end
            % new offsets: h_r = min(h_r, max{ H_r theta : Theta(t-1) cap data })
            Hall = [obj.HTheta; Hd]; kall_base = [obj.h; hd];
            opts = optimoptions('linprog', 'Display', 'off');
            hnew = obj.h;
            for r = 1:size(obj.HTheta,1)
                [~, fv, fl] = linprog(-obj.HTheta(r,:)', Hall, kall_base, [], [], [], [], opts);
                if fl == 1
                    hnew(r) = min(obj.h(r), -fv);
                end
            end
            obj.h = hnew;
            % containment guarantee (Lemma 2): theta* must remain inside Theta(t)
            assert(all(obj.HTheta * obj.theta_star <= obj.h + 1e-6), ...
                'Identifier: theta* fell outside Theta_i(t) (agent %d) -- containment violated.', obj.i);
            % active parameter: trust-region projection onto Theta(t)
            tp = obj.project(obj.theta_a);
            step = tp - obj.theta_a;
            step = max(min(step, obj.nu), -obj.nu);   % saturate at nu
            obj.theta_a = obj.theta_a + step;
            obj.log_vol();
        end

        function [Phi, b] = regress(obj, tp)
            %REGRESS  Regressor Phi(s) (n x q) and offset b(s) (n x 1) for a tuple.
            n = obj.sys.n; Phi = zeros(n, obj.q);
            for k = 1:obj.q
                Phi(:,k) = obj.sys.Ak{obj.i}{k}*tp.x + obj.sys.Bk{obj.i}{k}*tp.u;
            end
            b = tp.xnext - obj.sys.A0{obj.i}*tp.x - obj.sys.B0{obj.i}*tp.u - tp.coup;
        end

        function tp = project(obj, th0)
            %PROJECT  Euclidean projection of th0 onto Theta(t) = {H theta <= h}.
            opts = optimoptions('quadprog', 'Display', 'off');
            tp = quadprog(2*eye(obj.q), -2*th0, obj.HTheta, obj.h, [], [], [], [], th0, opts);
            if isempty(tp), tp = th0; end
        end

        function log_vol(obj)
            % log-volume proxy of Theta(t) (outer box of the fixed-normal polytope)
            eta = obj.h(1:obj.q) + obj.h(obj.q+1:end);    % width along each axis (h_+ + h_-)
            obj.vol_log(end+1) = sum(log(max(eta, realmin)));
        end

        function d = diam(obj)
            d = norm(obj.h(1:obj.q) + obj.h(obj.q+1:end));
        end
    end
end
