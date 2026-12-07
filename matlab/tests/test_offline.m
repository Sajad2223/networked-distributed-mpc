function tests = test_offline()
%TEST_OFFLINE  Verify the offline ingredients (tubes, terminal sets, conditions).
%   Runs the offline pipeline on Benchmark B (smaller/faster) and checks:
%   robust RPI invariance by sampling, terminal invariance under drift, the
%   small-gain conditions SG1-SG4, the Lemma-0 age formula, and that the
%   native robust tube contains the classical LTI mRPI cross-check.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
setup_paths();
cfg = default_config();
cfg.exp.mc_runs = 5;  % unused here but keep light
sys = sim.build_benchmark('B', cfg);
off = compute_tubes(sys, cfg, struct());
off = compute_terminal(sys, cfg, off);
off = compute_constants(sys, cfg, off);
tc.TestData.sys = sys; tc.TestData.off = off; tc.TestData.cfg = cfg;
end

function test_age_formula(tc)
c = tc.TestData.cfg.net; off = tc.TestData.off;
verifyEqual(tc, off.a_bar, c.tau_bar + (c.d_bar+1)*c.T_bar - 1);
end

function test_smallgain_conditions(tc)
off = tc.TestData.off;
verifyLessThan(tc, off.SG1_rho, 1);          % SG1 tube fixed point
verifyGreaterThanOrEqual(tc, off.SG2_slack, -1e-9);  % SG2 drift
verifyGreaterThanOrEqual(tc, off.SG3_slack, -1e-9);  % SG3 terminal drift
verifyLessThan(tc, off.kappaJ, 1);           % SG4 negotiation
verifyLessThanOrEqual(tc, off.rpi_residual, 1e-6);   % RPI inclusion certificate
end

function test_rpi_invariance_sampling(tc)
% Sample boundary points of E_i, propagate through A_K(theta_v) plus the
% worst-case total disturbance, and verify the image stays inside E_i.
sys = tc.TestData.sys; off = tc.TestData.off; cfg = tc.TestData.cfg;
rng(7);
for i = 1:sys.M
    Hi = off.HE{i}; psi = off.psiE{i};
    Vi = util.poly_vertices_2d(Hi, psi);          % vertices of E_i
    % vertices of Theta0 -> A_K matrices
    Vth = sys.Theta0{i}.vertices(); AK = {};
    for v=1:size(Vth,2), [A,B]=util.model_eval(sys,i,Vth(:,v)); AK{end+1}=A+B*off.K{i}; end %#ok
    for vi = 1:size(Vi,2)
        e = Vi(:,vi);
        for v = 1:numel(AK)
            % worst-case disturbance in direction of each facet checked below
            xnext_base = AK{v}*e;
            % the propagated point plus ANY admissible disturbance must lie in E_i;
            % check the support condition facet-by-facet (tight, no sampling of d)
            for l = 1:size(Hi,1)
                hl = Hi(l,:)';
                dsup = dtot_support(sys, cfg, off, i, hl);
                lhs = hl'*xnext_base + dsup;
                verifyLessThanOrEqual(tc, lhs, psi(l) + 1e-6);
            end
        end
    end
end
end

function test_terminal_invariance(tc)
% A_f Xf (+) Dz subseteq Xf, checked facet-by-facet.
sys = tc.TestData.sys; off = tc.TestData.off; cfg = tc.TestData.cfg;
ez = cfg.ctrl.eps_z; n = sys.n;
Dz = sets.Box(zeros(n,1), ez*ones(n,1));
for i = 1:sys.M
    P = off.Xf{i};
    for l = 1:size(P.H,1)
        hl = P.H(l,:)';
        lhs = util.supp_poly(P.H, P.k, off.Af{i}'*hl) + Dz.support(hl);
        verifyLessThanOrEqual(tc, lhs, P.k(l) + 1e-6);
    end
end
end

function test_mrpi_crosscheck(tc)
% The classical LTI mRPI of the nominal local error system (no coupling) must
% be contained in the native robust polytopic tube E_i.
sys = tc.TestData.sys; off = tc.TestData.off;
for i = 1:sys.M
    AKnom = off.Af{i};   % nominal closed loop
    Wloc = sys.W{i} + sets.Box(zeros(sys.n,1), off.dtheta0{i});  % local disturbance (no coupling)
    Elti = mrpi_ltis(AKnom, Wloc, 1e-3, 100);
    % E_lti subseteq E_i:  h_{Elti}(h_l) <= psi_i(l) for all facet normals
    Hi = off.HE{i}; psi = off.psiE{i};
    for l = 1:size(Hi,1)
        verifyLessThanOrEqual(tc, Elti.support(Hi(l,:)'), psi(l) + 1e-6);
    end
end
end

% ---- helper: support of the total disturbance D_tot,i in direction hl ----
function s = dtot_support(sys, cfg, off, i, hl)
s = sys.W{i}.support(hl) + off.dtheta0{i}'*abs(hl);
ez = cfg.ctrl.eps_z; qd = cfg.net.delta/2;
for j = sys.neigh{i}
    xi = sys.Aij{i,j}'*hl;
    s = s + util.supp_poly(off.HE{j}, off.psiE{j}, xi) ...
          + off.a_bar*off.Mf(j)*ez*sum(abs(xi)) + off.Mf(j)*qd*sum(abs(xi));
end
end
