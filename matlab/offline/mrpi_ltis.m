function [E, alpha, s] = mrpi_ltis(AK, W, eps, smax)
%MRPI_LTIS  Minimal RPI outer approximation for an LTI system (Rakovic 2005).
%   E approximates the mRPI of x^+ = AK x + w, w in W (a centered box), via the
%   standard epsilon-approximation:
%       find s, alpha with AK^s W subseteq alpha W, then
%       E = (1-alpha)^{-1} (+)_{k=0}^{s-1} AK^k W   (a zonotope).
%   AK must be Schur. Used only as an independent cross-check of the native
%   robust polytopic tube (the project runs MPT3-free; this is a second
%   reference implementation). W is a sets.Box centered at the origin.
if nargin < 3, eps = 1e-3; end
if nargin < 4, smax = 200; end
n = size(AK,1);
wr = W.r(:);                       % box half-widths (generators = diag(wr))
Hb = [eye(n); -eye(n)];            % box facet normals
hW = [wr; wr];                     % support of W in those normals
s = 0; alpha = inf;
while s < smax
    s = s + 1;
    As = AK^s;
    % alpha_s = max over facets f of h_{AK^s W}(f) / h_W(f)
    a = 0;
    for r = 1:size(Hb,1)
        f = Hb(r,:)';
        hAsW = wr' * abs(As' * f);          % support of AK^s W in dir f
        a = max(a, hAsW / hW(r));
    end
    if a <= eps/(eps+1)*0 + eps    % alpha small enough
        alpha = a; break;
    end
    alpha = a;
end
% E = (1-alpha)^{-1} sum_{k=0}^{s-1} AK^k W  as a zonotope (concatenate generators)
G = [];
Ak = eye(n);
for k = 0:s-1
    G = [G, Ak * diag(wr)]; %#ok<AGROW>
    Ak = AK * Ak;
end
G = G / (1 - alpha);
E = sets.Zono(zeros(n,1), G);
end
