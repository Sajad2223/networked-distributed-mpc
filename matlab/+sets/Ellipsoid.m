classdef Ellipsoid
    %ELLIPSOID  E(P, rho, c) = { x : (x-c)' P (x-c) <= rho^2 }, P > 0.
    %   The tube cross-section of the project is an ellipsoid: a P-weighted
    %   ball of radius rho. Support function is closed form:
    %       h_E(eta) = c'eta + rho * sqrt(eta' P^{-1} eta).
    %   Used by HPoly.pontryDiff for constraint tightening and by the
    %   coupling-disturbance support computations (all via support()).

    properties
        P      % n x n SPD shape matrix
        rho    % scalar radius (>= 0)
        c      % center (n x 1)
        Pinv   % cached inverse
    end

    methods
        function obj = Ellipsoid(P, rho, c)
            if nargin < 2, rho = 1; end
            if nargin < 3, c = zeros(size(P,1),1); end
            obj.P = (P + P')/2;
            obj.rho = rho;
            obj.c = c(:);
            obj.Pinv = inv(obj.P);
        end

        function n = dim(obj); n = size(obj.P,1); end

        function v = support(obj, eta)
            %SUPPORT  h_E(eta), columnwise for matrix eta.
            quad = sum((obj.Pinv * eta) .* eta, 1);     % eta' Pinv eta
            v = obj.c' * eta + obj.rho * sqrt(max(quad, 0));
            v = v(:);
        end

        function tf = contains(obj, x, tol)
            if nargin < 3, tol = 1e-9; end
            d = x - obj.c;
            q = sum((obj.P * d) .* d, 1);
            tf = q <= obj.rho^2 + tol;
        end

        function s = mtimes(A, obj)
            %MTIMES  linear image A*E = ellipsoid with shape (A P^{-1} A')^{-1}
            %   when A is invertible; otherwise returns a degenerate ellipsoid
            %   represented through its support (here A assumed invertible/square).
            if isnumeric(A) && isscalar(A)
                % scalar a: a*E = { a x } = ellipsoid shape P/a^2, radius |a|*rho
                s = sets.Ellipsoid(obj.P / (A^2), abs(A)*obj.rho, A*obj.c);
            elseif isnumeric(A) && size(A,1) == size(A,2)
                M = A * obj.Pinv * A';
                s = sets.Ellipsoid(inv((M+M')/2), obj.rho, A*obj.c);
            else
                error('Ellipsoid:mtimes', 'Only scalar or square invertible maps.');
            end
        end

        function b = outerBox(obj)
            n = dim(obj);
            r = zeros(n,1);
            for d = 1:n
                e = zeros(n,1); e(d) = 1;
                r(d) = obj.rho * sqrt(obj.Pinv(d,d));
            end
            b = sets.Box(obj.c, r);
        end

        function v = logvolproxy(obj)
            v = outerBox(obj).logvolproxy();
        end
    end
end
