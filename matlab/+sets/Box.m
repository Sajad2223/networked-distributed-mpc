classdef Box
    %BOX Axis-aligned box B(c, r) = { x : |x - c| <= r } (componentwise).
    %   Center c and radius r are n-by-1 column vectors, r >= 0.
    %   This is the workhorse set for disturbance/error sets in the project
    %   (all support functions are exact and O(n)).
    %
    %   Conventions: a "symmetric box" has c = 0. The notation B(r) in
    %   THEORY.md is sets.Box(zeros(size(r)), r).

    properties
        c   % center (n x 1)
        r   % radius (n x 1, >= 0)
    end

    methods
        function obj = Box(c, r)
            if nargin == 1
                % single-argument: symmetric box of radius c
                c = c(:);
                obj.c = zeros(size(c));
                obj.r = abs(c);
                return;
            end
            c = c(:); r = r(:);
            assert(numel(c) == numel(r), 'Box: c and r dimension mismatch');
            assert(all(r >= -1e-12), 'Box: negative radius');
            obj.c = c;
            obj.r = max(r, 0);
        end

        function n = dim(obj)
            n = numel(obj.c);
        end

        function v = support(obj, eta)
            %SUPPORT h_B(eta) = c'eta + r'|eta|, columnwise for matrix eta.
            v = obj.c' * eta + obj.r' * abs(eta);
            v = v(:);
        end

        function s = plus(a, b)
            %PLUS Minkowski sum. Box (+) Box = Box; Box (+) vector = shift.
            if isa(a, 'sets.Box') && isa(b, 'sets.Box')
                s = sets.Box(a.c + b.c, a.r + b.r);
            elseif isa(a, 'sets.Box') && isnumeric(b)
                s = sets.Box(a.c + b(:), a.r);
            elseif isnumeric(a) && isa(b, 'sets.Box')
                s = sets.Box(b.c + a(:), b.r);
            elseif isa(b, 'sets.Zono') || isa(a, 'sets.Zono')
                s = sets.Zono(a) + sets.Zono(b);
            else
                error('Box:plus', 'Unsupported operands for Minkowski sum.');
            end
        end

        function s = mtimes(a, b)
            %MTIMES  scalar*Box = Box; Matrix*Box = Zono (general), Box if diagonal.
            if isnumeric(a) && isscalar(a) && isa(b, 'sets.Box')
                s = sets.Box(a * b.c, abs(a) * b.r);
            elseif isa(a, 'sets.Box') && isnumeric(b) && isscalar(b)
                s = sets.Box(b * a.c, abs(b) * a.r);
            elseif isnumeric(a) && isa(b, 'sets.Box')
                % matrix map: A*B(c,r). Exact image is a zonotope A*c + A*diag(r)*[-1,1]^n.
                if isdiag(a)
                    s = sets.Box(a * b.c, abs(diag(a)) .* b.r);
                else
                    s = sets.Zono(a * b.c, a * diag(b.r));
                end
            else
                error('Box:mtimes', 'Unsupported operands.');
            end
        end

        function s = minus(a, b)
            %MINUS Pontryagin difference a (-) b for boxes (exact), or shift.
            if isa(a, 'sets.Box') && isa(b, 'sets.Box')
                s = sets.Box(a.c - b.c, a.r - b.r);   % radius clipped >= 0 in ctor
                assert(all(a.r - b.r >= -1e-9), 'Box:minus', ...
                    'Pontryagin difference empty (subtrahend too large).');
            elseif isa(a, 'sets.Box') && isnumeric(b)
                s = sets.Box(a.c - b(:), a.r);
            else
                error('Box:minus', 'Unsupported operands.');
            end
        end

        function tf = contains(obj, x, tol)
            %CONTAINS  elementwise membership test for points (columns of x).
            if nargin < 3, tol = 1e-9; end
            d = abs(x - obj.c);
            tf = all(d <= obj.r + tol, 1);
        end

        function P = toHPoly(obj)
            n = dim(obj);
            H = [eye(n); -eye(n)];
            k = [obj.c + obj.r; -(obj.c - obj.r)];
            P = sets.HPoly(H, k);
        end

        function Z = toZono(obj)
            Z = sets.Zono(obj.c, diag(obj.r));
        end

        function v = volume(obj)
            v = prod(2 * obj.r);
        end

        function v = logvolproxy(obj)
            %LOGVOLPROXY log-volume (sum of log side lengths); robust to flat boxes.
            v = sum(log(max(2 * obj.r, realmin)));
        end

        function r = radius(obj)
            r = obj.r;
        end

        function V = vertices(obj)
            %VERTICES enumerate 2^n vertices (small n only; for tests/plots).
            n = dim(obj);
            assert(n <= 12, 'Box:vertices too many vertices');
            signs = (dec2bin(0:2^n-1) - '0')';   % n x 2^n in {0,1}
            signs = 2 * signs - 1;
            V = obj.c + obj.r .* signs;
        end
    end
end
