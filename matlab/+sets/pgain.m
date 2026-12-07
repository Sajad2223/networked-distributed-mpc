function g = pgain(Pi, A, Pj)
%PGAIN  Induced P-gain of a linear map A from the Pj-norm to the Pi-norm:
%   g = max_{||e||_{Pj} <= 1} ||A e||_{Pi}
%     = || Pi^{1/2} A Pj^{-1/2} ||_2   (largest singular value).
%   Used for the coupling entries of the ellipsoidal tube fixed point:
%   the Pi-radius of A_ij * E_j(Pj, rho_j) equals rho_j * pgain(Pi,A_ij,Pj).
Si = sqrtm(Pi);
Sj = sqrtm(Pj);
g = norm(Si * A / Sj, 2);
end
