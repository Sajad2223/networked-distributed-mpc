function r = pradius(P, S)
%PRADIUS  P-norm radius of a set:  r = max_{d in S} sqrt(d' P d).
%   P is SPD. Exact (closed form / vertex) for the set types used by the
%   tube fixed point: centered Box, Zono, Ellipsoid, and their A*set images.
%   For a Minkowski sum, use sets.pradius_sum (triangle inequality).
%
%   - Box B(c=0,r):  max over 2^n sign vertices of sqrt(v' P v).
%   - Zono Z(0,G):   max over generator-cube vertices (exact for small g).
%   - Ellipsoid E(Q,rho,0):  rho * sqrt(lambda_max(P Q^{-1})) = rho*||P^{1/2}Q^{-1/2}||_2.

if isa(S, 'sets.Ellipsoid')
    assert(norm(S.c) < 1e-12, 'pradius: ellipsoid must be centered at origin');
    M = sqrtm(P) / sqrtm(S.P);          % P^{1/2} Q^{-1/2}
    r = S.rho * norm(M, 2);
elseif isa(S, 'sets.Box')
    assert(norm(S.c) < 1e-12, 'pradius: box must be centered at origin');
    V = S.vertices();                    % n x 2^n
    r = sqrt(max(sum((P*V).*V, 1)));
elseif isa(S, 'sets.Zono')
    assert(norm(S.c) < 1e-12, 'pradius: zonotope must be centered at origin');
    g = size(S.G, 2);
    if g <= 16
        signs = 2*(dec2bin(0:2^g-1)-'0')' - 1;   % g x 2^g
        V = S.G * signs;
        r = sqrt(max(sum((P*V).*V, 1)));
    else
        % fallback: outer box (conservative) for very wide zonotopes
        r = sets.pradius(P, S.toBox());
    end
else
    error('pradius: unsupported set type %s', class(S));
end
end
