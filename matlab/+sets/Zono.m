classdef Zono
    %ZONO Zonotope Z(c, G) = { c + G*xi : ||xi||_inf <= 1 }.
    %   c is n-by-1, G is n-by-g (generator matrix). Used for images of
    %   boxes under non-diagonal linear maps (e.g. K*E in input tightening).

    properties
        c   % center (n x 1)
        G   % generators (n x g)
    end

    methods
        function obj = Zono(varargin)
            if nargin == 1 && isa(varargin{1}, 'sets.Box')
                b = varargin{1};
                obj.c = b.c; obj.G = diag(b.r);
            elseif nargin == 1 && isa(varargin{1}, 'sets.Zono')
                obj = varargin{1};
            elseif nargin == 1 && isnumeric(varargin{1})
                v = varargin{1}(:);
                obj.c = v; obj.G = zeros(numel(v), 0);
            elseif nargin == 2
                obj.c = varargin{1}(:);
                obj.G = varargin{2};
                assert(size(obj.G, 1) == numel(obj.c) || isempty(obj.G), ...
                    'Zono: generator row dimension mismatch');
            else
                error('Zono:ctor', 'Bad arguments.');
            end
        end

        function n = dim(obj); n = numel(obj.c); end

        function v = support(obj, eta)
            %SUPPORT h_Z(eta) = c'eta + sum_i |g_i' eta| = c'eta + ||G'eta||_1.
            v = obj.c' * eta + sum(abs(obj.G' * eta), 1);
            v = v(:);
        end

        function s = plus(a, b)
            a = sets.Zono(a); b = sets.Zono(b);
            s = sets.Zono(a.c + b.c, [a.G, b.G]);
        end

        function s = mtimes(a, b)
            if isnumeric(a) && isa(b, 'sets.Zono')
                if isscalar(a)
                    s = sets.Zono(a * b.c, a * b.G);
                else
                    s = sets.Zono(a * b.c, a * b.G);
                end
            elseif isa(a, 'sets.Zono') && isnumeric(b) && isscalar(b)
                s = sets.Zono(b * a.c, b * a.G);
            else
                error('Zono:mtimes', 'Unsupported operands.');
            end
        end

        function b = toBox(obj)
            %TOBOX interval (axis-aligned) hull of the zonotope.
            r = sum(abs(obj.G), 2);
            b = sets.Box(obj.c, r);
        end

        function P = toHPoly(obj)
            P = toBox(obj).toHPoly();   % outer box H-rep; cheap, used for tightening only
        end

        function v = logvolproxy(obj)
            v = toBox(obj).logvolproxy();
        end
    end
end
