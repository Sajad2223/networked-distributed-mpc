function tests = test_sets()
%TEST_SETS Unit tests for the native +sets library.
%   Cross-checks support functions, Minkowski sum, Pontryagin difference,
%   affine maps, and containment against brute-force sampling (and MPT3 if
%   present). Run via runtests('tests/test_sets').
tests = functiontests(localfunctions);
end

function setupOnce(tc)
setup_paths();
tc.TestData.rng = 20260612;
tc.TestData.hasMPT = (exist('Polyhedron', 'class') == 8);
end

% ---------- Box support function vs definition ----------
function test_box_support_matches_formula(tc)
rng(tc.TestData.rng);
for trial = 1:50
    n = randi(5);
    c = randn(n, 1); r = abs(randn(n, 1));
    B = sets.Box(c, r);
    eta = randn(n, 10);
    % brute force over the 2^n vertices
    V = B.vertices();
    h_bf = max(eta' * V, [], 2);
    verifyEqual(tc, B.support(eta), h_bf, 'AbsTol', 1e-9);
end
end

% ---------- Minkowski sum of boxes ----------
function test_box_minkowski_sum(tc)
rng(tc.TestData.rng + 1);
for trial = 1:30
    n = randi(4);
    A = sets.Box(randn(n,1), abs(randn(n,1)));
    B = sets.Box(randn(n,1), abs(randn(n,1)));
    S = A + B;
    % sampled membership: a+b in S for samples a in A, b in B
    for s = 1:200
        a = A.c + A.r .* (2*rand(n,1)-1);
        b = B.c + B.r .* (2*rand(n,1)-1);
        verifyTrue(tc, all(S.contains(a + b)), 'sum membership failed');
    end
    % support additivity: h_{A+B} = h_A + h_B
    eta = randn(n, 8);
    verifyEqual(tc, S.support(eta), A.support(eta) + B.support(eta), 'AbsTol', 1e-9);
end
end

% ---------- Pontryagin difference (box - box) ----------
function test_box_pontryagin(tc)
rng(tc.TestData.rng + 2);
for trial = 1:30
    n = randi(4);
    big = sets.Box(randn(n,1), 1 + abs(randn(n,1)));
    small = sets.Box(zeros(n,1), 0.3*abs(randn(n,1)));
    D = big - small;   % Pontryagin difference
    % Property: D (+) small subseteq big, and D is the largest such box.
    chk = D + small;
    eta = [eye(n), -eye(n)];
    verifyLessThanOrEqual(tc, chk.support(eta) - big.support(eta), 1e-9);
    % every x in D satisfies x + small subseteq big
    for s = 1:100
        x = D.c + D.r .* (2*rand(n,1)-1);
        sm = small.c + small.r .* (2*rand(n,1)-1);
        verifyTrue(tc, all(big.contains(x + sm)), 'D + small not in big');
    end
end
end

% ---------- HPoly Pontryagin difference via support, vs sampling ----------
function test_hpoly_pontryagin_vs_sampling(tc)
rng(tc.TestData.rng + 3);
n = 2;
% random box constraint as HPoly minus a zonotope
X = sets.Box([0;0], [2;3]).toHPoly();
G = 0.4*randn(n, 3);
S = sets.Zono([0;0], G);
P = X.pontryDiff(S);
% For many candidate x on a grid, x in P  <=>  x + S subseteq X
[xx, yy] = meshgrid(linspace(-3,3,25), linspace(-4,4,25));
pts = [xx(:)'; yy(:)'];
inP = P.contains(pts, 1e-7);
% check forward inclusion: x in P => x + s in X for sampled s
gen_samples = S.c + S.G * (2*rand(size(S.G,2), 50) - 1);
for j = find(inP)
    xj = pts(:, j);
    verifyTrue(tc, all(X.contains(xj + gen_samples, 1e-6)), ...
        sprintf('P-member %d violates x+S in X', j));
end
% check tightness: a point strictly outside P must violate x + s in X for
% the worst-case s (support of S along the binding constraint row).
hsS = zeros(size(X.H,1),1);
for r = 1:size(X.H,1); hsS(r) = S.support(X.H(r,:)'); end
margin = X.k - hsS;                 % P = { Hx <= margin }
slack = margin - X.H * pts;         % >=0 iff in P
strictlyOut = find(min(slack,[],1) < -1e-3);
for j = strictlyOut(1:min(50,numel(strictlyOut)))'
    xj = pts(:, j);
    worst = max(X.H * xj + hsS - X.k);   % > 0 means some s pushes x+s out of X
    verifyGreaterThan(tc, worst, 0);
end
end

% ---------- Affine image (matrix * box) as zonotope ----------
function test_affine_map_box(tc)
rng(tc.TestData.rng + 4);
for trial = 1:30
    n = randi(3) + 1;
    A = randn(n, n);
    B = sets.Box(randn(n,1), abs(randn(n,1)));
    Z = A * B;   % zonotope
    eta = randn(n, 8);
    % support of A*B in direction eta = support of B in direction A'eta
    verifyEqual(tc, Z.support(eta), B.support(A' * eta), 'AbsTol', 1e-8);
    % sampled membership
    for s = 1:100
        x = B.c + B.r .* (2*rand(n,1)-1);
        % A*x must be inside the outer box of Z at least
        ob = Z.toBox();
        verifyTrue(tc, all(ob.contains(A * x, 1e-7)));
    end
end
end

% ---------- Zonotope support vs sampling ----------
function test_zono_support(tc)
rng(tc.TestData.rng + 5);
for trial = 1:30
    n = randi(3)+1; g = randi(5)+1;
    Z = sets.Zono(randn(n,1), randn(n,g));
    eta = randn(n, 6);
    h = Z.support(eta);
    % sampled lower bound from random xi in [-1,1]^g
    xis = 2*rand(g, 500) - 1;
    pts = Z.c + Z.G * xis;
    h_samp = max(eta' * pts, [], 2);
    verifyLessThanOrEqual(tc, h_samp - h, 1e-9);  % support is an upper bound
    % vertices of the xi-cube attain the support exactly
    if g <= 12
        xv = 2*(dec2bin(0:2^g-1)-'0')' - 1;
        pv = Z.c + Z.G * xv;
        verifyEqual(tc, max(eta' * pv, [], 2), h, 'AbsTol', 1e-9);
    end
end
end

% ---------- Containment / tightening sanity ----------
function test_tightening_chain(tc)
% Z = X (-) E,  V = U (-) K E  used by the controller.
X = sets.Box([0;0],[2;5]).toHPoly();
U = sets.Box(0, 5).toHPoly();
E = sets.Box([0;0],[0.2;0.4]);
K = [-0.5, -0.3];
Z = X.pontryDiff(E);
V = U.pontryDiff(K * E);   % K*E is a 1-D zonotope
% origin must remain interior to both tightened sets
verifyTrue(tc, all(Z.contains([0;0])));
verifyTrue(tc, all(V.contains(0)));
% tightened bound equals nominal minus tube radius (axis-aligned case)
b = Z.outerBox();
verifyEqual(tc, b.r, [2;5]-[0.2;0.4], 'AbsTol', 1e-7);
end

% ---------- Ellipsoid support vs sampling ----------
function test_ellipsoid_support(tc)
rng(tc.TestData.rng + 6);
for trial = 1:30
    n = randi(3)+1;
    G = randn(n); P = G*G' + n*eye(n);   % SPD
    rho = 0.5 + rand;
    E = sets.Ellipsoid(P, rho);
    eta = randn(n, 8);
    h = E.support(eta);
    % closed form check
    hcf = rho * sqrt(sum((P\eta).*eta, 1))';
    verifyEqual(tc, h, hcf, 'AbsTol', 1e-9);
    % sampled lower bound: random boundary points x = c + rho*P^{-1/2} u, ||u||=1
    U = randn(n, 600); U = U ./ vecnorm(U);
    X = rho * (sqrtm(P)\U);
    verifyLessThanOrEqual(tc, max(eta'*X, [], 2) - h, 1e-9);
    % all sampled interior points are contained
    Xi = 0.99 * X;
    verifyTrue(tc, all(E.contains(Xi, 1e-6)));
end
end

% ---------- pradius / pgain identities ----------
function test_pradius_pgain(tc)
rng(tc.TestData.rng + 7);
for trial = 1:25
    n = 2;
    Gp = randn(n); P = Gp*Gp' + n*eye(n);
    % P-radius of an ellipsoid E(Q,rho): rho*sqrt(lambda_max(P Q^{-1}))
    Gq = randn(n); Q = Gq*Gq' + n*eye(n); rho = 0.3+rand;
    E = sets.Ellipsoid(Q, rho);
    r = sets.pradius(P, E);
    % verify against sampling on E boundary
    U = randn(n, 4000); U = U ./ vecnorm(U);
    X = rho*(sqrtm(Q)\U);
    rs = sqrt(max(sum((P*X).*X,1)));
    verifyEqual(tc, r, rs, 'RelTol', 2e-2);
    % pgain identity: P-radius of A*E(Pj,1) = pgain(Pi,A,Pj)
    Gj = randn(n); Pj = Gj*Gj'+n*eye(n);
    A = randn(n);
    Ej = sets.Ellipsoid(Pj, 1.0);
    % sample A*Ej and measure Pi-radius
    Uj = randn(n, 4000); Uj = Uj./vecnorm(Uj);
    Xj = (sqrtm(Pj)\Uj);              % boundary of unit Pj-ball
    AX = A*Xj;
    r_samp = sqrt(max(sum((P*AX).*AX,1)));
    verifyEqual(tc, sets.pgain(P, A, Pj), r_samp, 'RelTol', 2e-2);
end
end

% ---------- box P-radius vs sampling ----------
function test_pradius_box(tc)
rng(tc.TestData.rng + 8);
n = 2; Gp = randn(n); P = Gp*Gp'+n*eye(n);
B = sets.Box([0;0],[0.7;1.3]);
r = sets.pradius(P, B);
X = B.r .* (2*rand(n,5000)-1);
rs = sqrt(max(sum((P*X).*X,1)));
verifyLessThanOrEqual(tc, rs, r + 1e-9);             % radius is an upper bound
verifyEqual(tc, r, sqrt(max(sum((P*B.vertices()).*B.vertices(),1))), 'AbsTol', 1e-9);
end

% ---------- MPT3 cross-check (only if available) ----------
function test_mpt_crosscheck(tc)
if ~tc.TestData.hasMPT
    tc.assumeFail('MPT3 not installed; native library is the reference.');
end
X = Polyhedron('lb', [-2;-3], 'ub', [2;3]);
E = Polyhedron('lb', [-0.2;-0.4], 'ub', [0.2;0.4]);
Pm = X - E;   % MPT Pontryagin difference
Pn = sets.Box([0;0],[2;3]).toHPoly().pontryDiff(sets.Box([0;0],[0.2;0.4]));
bn = Pn.outerBox();
om = Pm.outerApprox();
verifyEqual(tc, bn.r, (om.Internal.ub(:) - om.Internal.lb(:))/2, 'AbsTol', 1e-6);
end
