function H = dirset(P, ndir)
%DIRSET  A set of unit normal directions capturing a P-ellipsoid geometry.
%   Returns H (ndir x n): rows are directions spread over the unit sphere in
%   the P-metric, used as fixed facet normals for the polytopic RPI tube and
%   terminal sets. For n=2 the directions are evenly spaced angles mapped
%   through P^{-1/2} then renormalized (denser where the ellipse is long).
n = size(P, 1);
if nargin < 2, ndir = max(16, 4*n); end
if n == 2
    ang = linspace(0, 2*pi, ndir+1); ang(end) = [];
    U = [cos(ang); sin(ang)];                 % uniform on circle
    H = (sqrtm(P) \ U);                        % map into P-ellipsoid frame
    H = (H ./ vecnorm(H))';                    % renormalize rows
else
    % general n: axis directions + random great-circle samples (seedless,
    % deterministic via a fixed Hadamard-like spread).
    Hax = [eye(n); -eye(n)];
    extra = max(0, ndir - 2*n);
    G = zeros(extra, n);
    for r = 1:extra
        v = cos((1:n)*r*pi/(extra+1));
        G(r, :) = v / norm(v);
    end
    H = [Hax; G];
end
% always include the box axes so state/input constraints are exactly representable
H = [eye(n); -eye(n); H];
% de-duplicate near-equal rows
keep = true(size(H,1),1);
for a = 1:size(H,1)
    if ~keep(a), continue; end
    for b = a+1:size(H,1)
        if keep(b) && norm(H(a,:)-H(b,:)) < 1e-9
            keep(b) = false;
        end
    end
end
H = H(keep, :);
end
