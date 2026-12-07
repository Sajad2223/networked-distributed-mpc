function sys = build_benchmark(name, cfg)
%BUILD_BENCHMARK Construct the affine-parametric networked system struct.
%   sys = build_benchmark('A', cfg)  chain of M mass-spring-damper carts.
%   sys = build_benchmark('B', cfg)  6-zone 2x3 thermal grid.
%
%   Returns a struct with fields documented in NOTATION.md:
%     M,n,m,q, adj, neigh, A0,Ak,B0,Bk, Aij, theta_true, Theta0,
%     X,U,W (sets.Box), Q,R, x0, name, label.
%   All local models are discrete-time (forward Euler) and affine in theta.

switch upper(name)
    case 'A', sys = build_A(cfg.benchA);
    case 'B', sys = build_B(cfg.benchB);
    otherwise, error('build_benchmark: unknown benchmark %s', name);
end
sys.name = upper(name);
sys = finalize(sys);
end

% ======================================================================
function sys = build_A(p)
%BUILD_A Chain of M carts: path graph 1-2-...-M.
M = p.M; n = p.n; m = p.m; Ts = p.Ts; mass = p.mass;
adj = zeros(M);
for i = 1:M-1, adj(i,i+1) = 1; adj(i+1,i) = 1; end
sys.M = M; sys.n = n; sys.m = m; sys.adj = adj; sys.q = 2*ones(1,M);

for i = 1:M
    deg = sum(adj(i,:));
    % continuous self dynamics (nominal), uncertain spring/damper offsets
    Ac = [0, 1; -(p.k0 + deg*p.kc)/mass, -p.c0/mass];
    Bc = [0; 1/mass];
    sys.A0{i} = eye(n) + Ts*Ac;
    sys.Ak{i}{1} = Ts*[0,0; -1/mass, 0];   % theta1: spring offset
    sys.Ak{i}{2} = Ts*[0,0; 0, -1/mass];   % theta2: damper offset
    sys.B0{i} = Ts*Bc;
    sys.Bk{i}{1} = zeros(n,m); sys.Bk{i}{2} = zeros(n,m);
    sys.theta_true{i} = p.theta_true(:);
    sys.Theta0{i} = sets.Box(zeros(2,1), p.theta_box(:));
    sys.X{i} = sets.Box(zeros(n,1), p.x_max(:));
    sys.U{i} = sets.Box(0, p.u_max);
    sys.W{i} = sets.Box(zeros(n,1), p.w_max(:));
    sys.Q{i} = p.Q; sys.R{i} = p.R;
end
% coupling: adjacent carts share a spring kc (acts through position)
for i = 1:M
    for j = find(adj(i,:))
        sys.Aij{i,j} = Ts*[0,0; p.kc/mass, 0];
    end
end
% alternating-sign initial conditions at x0_frac of the position bound
for i = 1:M
    s = (-1)^i;
    sys.x0{i} = [s*p.x0_frac*p.x_max(1); 0];
end
sys.label = sprintf('Benchmark A: %d-cart mass-spring-damper chain', M);
end

% ======================================================================
function sys = build_B(p)
%BUILD_B 6-zone thermal network on a 2x3 grid.
M = p.M; n = p.n; m = p.m; Ts = p.Ts;
% 2x3 grid:  1-2-3 / 4-5-6  with vertical links 1-4,2-5,3-6
adj = zeros(M);
edges = [1 2; 2 3; 4 5; 5 6; 1 4; 2 5; 3 6];
for e = 1:size(edges,1)
    a = edges(e,1); b = edges(e,2); adj(a,b)=1; adj(b,a)=1;
end
sys.M = M; sys.n = n; sys.m = m; sys.adj = adj; sys.q = 2*ones(1,M);

for i = 1:M
    deg = sum(adj(i,:));
    Ac = [ (-p.Uzm - p.Uze - deg*p.Uc)/p.Cz,  p.Uzm/p.Cz;
            p.Uzm/p.Cm,                       -p.Uzm/p.Cm ];
    Bc = [1/p.Cz; 0];
    sys.A0{i} = eye(n) + Ts*Ac;
    sys.Ak{i}{1} = Ts*[-1/p.Cz, 0; 0, 0];                 % theta1: envelope conductance Uze
    sys.Ak{i}{2} = Ts*[-1/p.Cz, 1/p.Cz; 1/p.Cm, -1/p.Cm];  % theta2: zone-mass conductance Uzm
    sys.B0{i} = Ts*Bc;
    sys.Bk{i}{1} = zeros(n,m); sys.Bk{i}{2} = zeros(n,m);
    sys.theta_true{i} = p.theta_true(:);
    sys.Theta0{i} = sets.Box(zeros(2,1), p.theta_box(:));
    sys.X{i} = sets.Box(zeros(n,1), p.x_max(:));
    sys.U{i} = sets.Box(0, p.u_max);
    sys.W{i} = sets.Box(zeros(n,1), p.w_max(:));
    sys.Q{i} = p.Q; sys.R{i} = p.R;
end
for i = 1:M
    for j = find(adj(i,:))
        sys.Aij{i,j} = Ts*[p.Uc/p.Cz, 0; 0, 0];
    end
end
for i = 1:M
    s = (-1)^i;
    sys.x0{i} = [s*p.x0_frac*p.x_max(1); 0];
end
sys.label = sprintf('Benchmark B: %d-zone thermal grid', M);
end

% ======================================================================
function sys = finalize(sys)
M = sys.M;
sys.neigh = cell(1, M);
for i = 1:M
    sys.neigh{i} = find(sys.adj(i,:));
end
% sanity: connected graph
assert(graph_connected(sys.adj), 'build_benchmark: coupling graph not connected');
end

function tf = graph_connected(adj)
M = size(adj,1);
seen = false(1,M); stack = 1; seen(1) = true;
while ~isempty(stack)
    v = stack(end); stack(end) = [];
    for w = find(adj(v,:))
        if ~seen(w), seen(w) = true; stack(end+1) = w; end %#ok
    end
end
tf = all(seen);
end
