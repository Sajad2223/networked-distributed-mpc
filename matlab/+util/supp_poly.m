function h = supp_poly(H, k, Eta)
%SUPP_POLY  Support of polytope { x : H x <= k } in directions Eta (columns).
%   Uses 2D vertex enumeration when n=2 (fast, no LP); LP otherwise.
%   Returns h (one value per column of Eta).
n = size(H, 2);
Eta = reshape(Eta, n, []);
if n == 2
    V = util.poly_vertices_2d(H, k);
    assert(~isempty(V), 'supp_poly: empty/unbounded polytope');
    h = max(V' * Eta, [], 1)';
else
    opts = optimoptions('linprog', 'Display', 'off');
    h = zeros(size(Eta,2), 1);
    for j = 1:size(Eta,2)
        [~, fv, fl] = linprog(-Eta(:,j), H, k, [], [], [], [], opts);
        assert(fl == 1, 'supp_poly: LP failed');
        h(j) = -fv;
    end
end
end
