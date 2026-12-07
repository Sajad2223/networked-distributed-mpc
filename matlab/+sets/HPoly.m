classdef HPoly
    %HPOLY Halfspace polytope P = { x : H x <= k }.
    %   Primary representation for constraint sets X, U, terminal set Xf, and
    %   the parameter set Theta. Pontryagin difference and tightening use
    %   support functions only (no vertex enumeration), per the project's
    %   numerical-hygiene rule.

    properties
        H   % m x n
        k   % m x 1
    end

    methods
        function obj = HPoly(H, k)
            obj.H = H;
            obj.k = k(:);
            assert(size(H, 1) == numel(obj.k), 'HPoly: H/k row mismatch');
        end

        function n = dim(obj); n = size(obj.H, 2); end

        function tf = contains(obj, x, tol)
            if nargin < 3, tol = 1e-9; end
            tf = all(obj.H * x <= obj.k + tol, 1);
        end

        function P = pontryDiff(obj, S)
            %PONTRYDIFF  P (-) S = { x : H x <= k - h_S(H_row') }.
            %   S is any set object exposing support(eta). Exact for convex S.
            hs = zeros(size(obj.H, 1), 1);
            for r = 1:size(obj.H, 1)
                hs(r) = S.support(obj.H(r, :)');
            end
            P = sets.HPoly(obj.H, obj.k - hs);
        end

        function P = minus(obj, S)
            if isnumeric(S)
                P = sets.HPoly(obj.H, obj.k + obj.H * S(:));   % shift by -S
            else
                P = pontryDiff(obj, S);
            end
        end

        function P = plus(obj, v)
            assert(isnumeric(v), 'HPoly:plus only supports vector shift');
            P = sets.HPoly(obj.H, obj.k + obj.H * v(:));
        end

        function v = support(obj, eta, opts)
            %SUPPORT h_P(eta) via LP: max eta'x s.t. Hx <= k.
            if nargin < 3
                opts = optimoptions('linprog', 'Display', 'off');
            end
            v = zeros(size(eta, 2), 1);
            for j = 1:size(eta, 2)
                [~, fval, flag] = linprog(-eta(:, j), obj.H, obj.k, [], [], [], [], opts);
                assert(flag == 1, 'HPoly:support LP failed (flag %d)', flag);
                v(j) = -fval;
            end
        end

        function P = intersect(obj, Q)
            P = sets.HPoly([obj.H; Q.H], [obj.k; Q.k]);
        end

        function P = mtimes(A, obj)
            %MTIMES  invertible-map image A*P = { y : H A^{-1} y <= k }.
            assert(isnumeric(A) && size(A,1) == size(A,2), 'HPoly:mtimes needs square A');
            P = sets.HPoly(obj.H / A, obj.k);
        end

        function [tf, msg] = isErrFree(obj)
            %ISERRFREE quick nonemptiness check via Chebyshev center LP.
            n = dim(obj);
            Hn = sqrt(sum(obj.H.^2, 2));
            f = [zeros(n, 1); -1];
            A = [obj.H, Hn];
            opts = optimoptions('linprog', 'Display', 'off');
            [~, fval, flag] = linprog(f, A, obj.k, [], [], [], [], opts);
            tf = (flag == 1) && (-fval > -1e-9);
            msg = sprintf('Chebyshev radius %.3g (flag %d)', -fval, flag);
        end

        function v = logvolproxy(obj)
            %LOGVOLPROXY log-volume of the axis-aligned outer box (cheap proxy).
            n = dim(obj);
            lo = zeros(n, 1); hi = zeros(n, 1);
            for d = 1:n
                e = zeros(n, 1); e(d) = 1;
                hi(d) = support(obj, e);
                lo(d) = -support(obj, -e);
            end
            v = sum(log(max(hi - lo, realmin)));
        end

        function b = outerBox(obj)
            n = dim(obj);
            lo = zeros(n, 1); hi = zeros(n, 1);
            for d = 1:n
                e = zeros(n, 1); e(d) = 1;
                hi(d) = support(obj, e);
                lo(d) = -support(obj, -e);
            end
            b = sets.Box((hi + lo)/2, (hi - lo)/2);
        end
    end
end
