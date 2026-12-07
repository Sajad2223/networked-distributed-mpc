function C = condense(A, B, N, Q, R, P)
%CONDENSE  Condensed prediction and cost matrices for one agent.
%   Nominal dynamics  z(k+1) = A z(k) + B v(k) + g(k),  k = 0..N-1.
%   Decision = (z0, V) with V = [v(0);...;v(N-1)]; coupling G = [g(0);...;g(N-1)].
%   Stacked states Z = [z(0);...;z(N)] satisfy
%       Z = Sz0 z0 + Sv V + Sg G.
%   Cost  J = Z' Qbar Z + V' Rbar V  with Qbar = blkdiag(Q,..,Q,P), Rbar = blkdiag(R..R).
%   Returns struct C with Sz0, Sv, Sg and the Hessian/linear-term builders in
%   the decision d = [z0; V]:
%       J(d, G) = d' H d + 2 (Sg G)' Qbar (Sz0 z0 + Sv V) + const,
%   i.e. H (constant), and f(G) the linear term so grad = 2 H d + 2 f(G).
n = size(A,1); m = size(B,2);
Sz0 = zeros((N+1)*n, n);
Sv  = zeros((N+1)*n, N*m);
Sg  = zeros((N+1)*n, N*n);
Sz0(1:n, :) = eye(n);
for k = 1:N
    rows = k*n + (1:n); prev = (k-1)*n + (1:n);
    Sz0(rows, :) = A * Sz0(prev, :);
    Sv(rows, :)  = A * Sv(prev, :);
    Sv(rows, (k-1)*m + (1:m)) = B;
    Sg(rows, :)  = A * Sg(prev, :);
    Sg(rows, (k-1)*n + (1:n)) = eye(n);
end
Qbar = kron(eye(N+1), Q); Qbar((N)*n+1:end, (N)*n+1:end) = P;
Rbar = kron(eye(N), R);

Sx = [Sz0, Sv];               % Z = Sx d + Sg G,  d = [z0; V]
RbarFull = blkdiag(zeros(n), Rbar);   % R acts on V only
H = Sx' * Qbar * Sx + RbarFull;
H = (H + H')/2;

C.n=n; C.m=m; C.N=N;
C.Sz0=Sz0; C.Sv=Sv; C.Sg=Sg; C.Sx=Sx;
C.Qbar=Qbar; C.Rbar=Rbar; C.H=H;
% linear term wrt d for a given coupling G:  grad_d J = 2 H d + 2 fG(G)
C.fG = @(G) Sx' * Qbar * Sg * G;
% map decision -> stacked states / inputs
C.Z  = @(d, G) Sx*d + Sg*G;
end
