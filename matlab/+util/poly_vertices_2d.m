function V = poly_vertices_2d(H, k)
%POLY_VERTICES_2D  Vertices of a bounded 2D polytope { x in R^2 : H x <= k }.
%   Pairwise-intersect constraint lines and keep feasible intersections.
%   Returns V (2 x nv). Robust for the small facet counts used by the tube
%   and terminal computations.
m = size(H, 1);
assert(size(H,2) == 2, 'poly_vertices_2d: 2D only');
V = zeros(2, 0);
tol = 1e-7;
for a = 1:m-1
    for b = a+1:m
        M = [H(a,:); H(b,:)];
        if abs(det(M)) < 1e-10, continue; end
        x = M \ [k(a); k(b)];
        if all(H*x <= k + tol*max(1, max(abs(k))))
            V(:, end+1) = x; %#ok<AGROW>
        end
    end
end
% dedupe
if ~isempty(V)
    keep = true(1, size(V,2));
    for a = 1:size(V,2)
        if ~keep(a), continue; end
        for b = a+1:size(V,2)
            if keep(b) && norm(V(:,a)-V(:,b)) < 1e-7, keep(b) = false; end
        end
    end
    V = V(:, keep);
end
end
