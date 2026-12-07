# NOTATION.md — symbol ↔ code mapping (single source of truth)

Kept in sync with THEORY.md and the MATLAB code. Every paper symbol appears here
with its code variable name. Update this file in the same commit as any rename.

## Indices and graph

| Paper symbol | Meaning | Code |
|---|---|---|
| $M$ | number of subsystems | `cfg.bench*.M`, `sys.M` |
| $i, j$ | agent indices | `i`, `j` |
| $\mathcal{G} = (\mathcal{V}, \mathcal{E})$ | undirected connected coupling graph | `sys.adj` (adjacency matrix) |
| $\mathcal{N}_i$ | neighbor set of agent $i$ | `sys.neigh{i}` |
| $t$ | closed-loop time step | `t` |
| $k$ | prediction index, $k = 0..N$ | `k` |
| $N$ | prediction horizon | `cfg.ctrl.N` |
| $T$ | closed-loop length | `cfg.ctrl.T_sim` |

## Dynamics and uncertainty

| Paper symbol | Meaning | Code |
|---|---|---|
| $x_i \in \mathbb{R}^{n_i}$ | local state | `x{i}` |
| $u_i \in \mathbb{R}^{m_i}$ | local input | `u{i}` |
| $A_{ii}(\theta_i), B_i(\theta_i)$ | affine-in-parameter local model | `sys.A0{i}, sys.Ak{i}{k}, sys.B0{i}, sys.Bk{i}{k}` |
| $A_{ij}$ | known coupling matrices | `sys.Aij{i,j}` |
| $\theta_i^\ast$ | true parameter | `sys.theta_true{i}` |
| $\Theta_i^0$ | initial parameter polytope | `id_state{i}.Theta0` |
| $\Theta_i(t)$ | non-falsified set at time $t$ | `id_state{i}.Theta` |
| $\hat\theta_i(t)$ | point estimate (projection) | `id_state{i}.theta_hat` |
| $q_i$ | number of uncertain parameters | `sys.q(i)` |
| $w_i(t) \in \mathcal{W}_i$ | additive disturbance | `w{i}`, set `sys.W{i}` |
| $\mathcal{X}_i, \mathcal{U}_i$ | state/input constraint polytopes | `sys.X{i}`, `sys.U{i}` |

## Network (N1–N4)

| Paper symbol | Meaning | Code |
|---|---|---|
| $\bar\tau$ | max delay | `cfg.net.tau_bar` |
| $\bar d$ | max consecutive dropouts | `cfg.net.d_bar` |
| $\bar T$ | max inter-transmission interval | `cfg.net.T_bar` |
| $\delta$ | quantizer resolution | `cfg.net.delta` |
| $\mathcal{Q}_\delta$ | quantization error set | `consts.Qdelta` |
| $s_{ij}(t)$ | freshest timestamp from $j$ at $i$ | `netstate.stamp(i,j)` |
| $a_{ij}(t)$ | information age | `netstate.age(i,j)` |
| $\bar a$ | proven worst-case age (Lemma 0) | `consts.a_bar` |

## Tubes, promises, error sets

| Paper symbol | Meaning | Code |
|---|---|---|
| $z_i(k \mid t)$ | nominal/reference plan | `plan{i}.z` |
| $v_i(k \mid t)$ | nominal input plan | `plan{i}.v` |
| $K_i$ | prestabilizing tube gain | `off.K{i}` |
| $P_i$ | tube metric / terminal cost (DARE) | `off.P{i}` |
| $\lambda_i$ | $P_i$-contraction rate of $A_{K,i}$ over $\Theta_i^0$ | `off.lambda(i)` |
| $\mathcal{E}_i$ | rigid RPI tube cross-section $\{H_{E,i}e\le 1\}$ | `off.E{i}` (H,k) |
| $\rho_{E,i}$ | $P_i$-radius of the tube cross-section | `off.rhoE(i)` |
| $s_{X,i}, s_{U,i}$ | tube support tightenings of $\mathcal{X}_i,\mathcal{U}_i$ | `off.sX{i}`, `off.sU{i}` |
| $\varepsilon_z$ | promise-drift budget | `cfg.ctrl.eps_z` |
| $\mathcal{D}_z$ | drift set $\{\|d\|_\infty \le \varepsilon_z\}$ | `consts.Dz` |
| $\mathcal{C}_j(\bar a, \delta)$ | unified information-error set (Lemma 1) | `consts.C{j}` |
| $\Phi_i$ | coupling disturbance set $\bigoplus_j A_{ij}\mathcal{C}_j$ | `consts.Phi{i}` |
| $\mathcal{D}_{\theta,i}$ | parametric-mismatch bound set | `consts.Dtheta{i}` |
| $\mathcal{Z}_i, \mathcal{V}_i$ | tightened state/input sets | `off.Z{i}`, `off.V{i}` |
| $\mathcal{X}_i^f, P_i, K_i^f$ | terminal set, cost, gain | `off.Xf{i}`, `off.P{i}`, `off.Kf{i}` |

## Negotiation and performance

| Paper symbol | Meaning | Code |
|---|---|---|
| $p$ | negotiation sweeps per step | `cfg.ctrl.p_sweeps` |
| $w_i$ (sweep weight) | convex-combination weight | `cfg.ctrl.jacobi_w` |
| $\rho$ | linear convergence rate of sweeps | `consts.rho` |
| $J_{cl}$ | closed-loop cost | `log.Jcl` |
| $c_1, c_2(\delta,\bar a)$ | Theorem 4 constants | `consts.c1`, `consts.c2` |
| $b$ | bits per coordinate, $\delta \sim 2^{-b}$ | `bits` |
| $B$ | per-step bit budget | `budget_bits` |

## Terminal extension, active model, conditions

| Paper symbol | Meaning | Code |
|---|---|---|
| $A_j^f$ | public terminal map $A_{jj}(\bar\theta_j)+B_j(\bar\theta_j)K_j^f$ | `off.Af{j}` |
| $M_{f,j}$ | extension amplification $\sup_r\|(A_j^f)^r\|_\infty$ | `consts.Mf(j)` |
| $\bar L_i$ | finite envelope $\max_{\mathrm{vert}\Theta_i^0}\lvert A_{K,i}\rvert$ (re-anchoring only) | `off.Lbar{i}` |
| $g_{ij}$ | coupling $P$-gain $\|P_i^{1/2}A_{ij}P_j^{-1/2}\|_2$ | `off.G(i,j)` |
| $\hat\theta_i^a$ | active nominal parameter (cost/predictions only) | `ctrl_state{i}.theta_a` |
| $\bar d_{\theta,i}$ | fixed $\Theta_i^0$-level parametric-mismatch radius | `consts.dtheta0{i}` |
| $\nu_i$ | active-model trust region | `cfg.ctrl.nu` |
| $f_i(k), \gamma_i(k), \gamma_{v,i}(k)$ | re-anchoring deviation/margins | `off.fdev{i}`, `off.gam{i}`, `off.gamv{i}` |
| $\mathcal{S}_{g,i}$ | per-step re-anchoring input set, radius $s_{g,i}$ | `consts.sg{i}` |
| $S_w$ | identifier buffer / PE window length | `cfg.id.window` |
| SG1–SG4 | smallness conditions (tube/drift/terminal/negotiation) | checked in `compute_constants.m` |
| T1–T3 | terminal conditions | checked in `compute_terminal.m` |
| $\kappa_J, \rho_J$ | negotiation contraction / sweep rate | `consts.kappaJ`, `consts.rho` |

(Expanded as THEORY.md and the code grow; the table above is normative.)
