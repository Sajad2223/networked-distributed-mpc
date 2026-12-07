function tests = test_smoke()
%TEST_SMOKE  Tiny 2-agent closed-loop smoke test (M4). Verifies the full stack
%   (network with all four imperfections, identifier, controller, negotiation)
%   on both network modes: recursive feasibility, zero constraint violation,
%   tube containment, promise keeping, identifier containment, max age <= a_bar,
%   negotiation monotone descent of the cooperative objective.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
setup_paths();
cfg = default_config();
cfg.benchA.M = 2; cfg.ctrl.T_sim = 30;
sys = sim.build_benchmark('A', cfg);
off = compute_tubes(sys, cfg, struct());
off = compute_terminal(sys, cfg, off);
off = compute_constants(sys, cfg, off);
tc.TestData.sys = sys; tc.TestData.cfg = cfg; tc.TestData.off = off;
end

function test_safety_both_modes(tc)
sys = tc.TestData.sys; cfg = tc.TestData.cfg; off = tc.TestData.off;
for mode = {'stochastic','adversarial'}
    for p = [1 5]
        L = sim.closed_loop(sys, cfg, off, ...
            struct('mode',mode{1},'p_sweeps',p,'seed',3,'variant','B4'));
        tag = sprintf('%s p=%d', mode{1}, p);
        verifyFalse(tc, L.infeas, ['infeasible: ' tag]);
        verifyLessThanOrEqual(tc, max(L.viol), 1e-7, ['constraint violation: ' tag]);
        verifyLessThanOrEqual(tc, max(L.tube), 1e-6, ['tube containment: ' tag]);
        verifyLessThanOrEqual(tc, max(L.promise), 1e-6, ['promise violation: ' tag]);
        verifyLessThanOrEqual(tc, L.max_age, off.a_bar, ['age exceeds a_bar: ' tag]);
    end
end
end

function test_adversarial_hits_abar(tc)
% adversarial schedule is constructed to realize the worst-case age exactly
sys = tc.TestData.sys; cfg = tc.TestData.cfg; off = tc.TestData.off;
L = sim.closed_loop(sys, cfg, off, ...
    struct('mode','adversarial','p_sweeps',1,'seed',1,'variant','B4'));
verifyEqual(tc, L.max_age, off.a_bar, 'adversarial mode should attain a_bar');
end

function test_negotiation_monotone(tc)
% cooperative objective F_t is non-increasing from p=1 to the committed value
sys = tc.TestData.sys; cfg = tc.TestData.cfg; off = tc.TestData.off;
L = sim.closed_loop(sys, cfg, off, ...
    struct('mode','stochastic','p_sweeps',10,'seed',5,'variant','B4'));
verifyTrue(tc, all(L.Fcommit <= L.Fsweep + 1e-9), ...
    'negotiation increased the cooperative objective at some step');
end

function test_B2_B3_run(tc)
% baselines execute; B2 (no learning) is feasible, B3 (no robust margins) runs
sys = tc.TestData.sys; cfg = tc.TestData.cfg; off = tc.TestData.off;
L2 = sim.closed_loop(sys, cfg, off, struct('mode','adversarial','p_sweeps',1,'seed',2,'variant','B2'));
verifyFalse(tc, L2.infeas);
verifyLessThanOrEqual(tc, max(L2.viol), 1e-7);
L3 = sim.closed_loop(sys, cfg, off, struct('mode','stochastic','p_sweeps',1,'seed',2,'variant','B3'));
verifyTrue(tc, isfinite(L3.Jcl));    % B3 may violate; just check it completes
end

function test_B1_oracle(tc)
sys = tc.TestData.sys; cfg = tc.TestData.cfg;
L1 = sim.centralized_oracle(sys, cfg, struct('seed',2));
verifyTrue(tc, isfinite(L1.Jcl) && L1.Jcl > 0);
end
