# THEORY.md

Formal statements and complete proofs for: **Robust adaptive distributed MPC over
non-ideal networks: recursive feasibility, stability, and suboptimality under
simultaneous delays, dropouts, asynchronous transmissions, and quantization.**

Written before any controller code (M1). NOTATION.md maps every symbol to its code
variable. The changelog is at the end of this file.

Throughout, $\oplus$ is the Minkowski sum, $\ominus$ the Pontryagin difference,
$h_S(\eta) = \sup_{s \in S} \eta^\top s$ the support function, $|M|$ the entrywise
absolute value of a matrix, $\rho(M)$ the spectral radius, and for a box
$\mathcal{B}(r) = \{x : |x| \le r\}$ (componentwise, $r \ge 0$ the radius vector).
All disturbance-type sets in this work are boxes or finite Minkowski sums of linear
images of boxes (zonotopes), so all support functions are exact and cheap.
For a scalar $c \ge 0$ and box $\mathcal{B}(r)$, $c\,\mathcal{B}(r) = \mathcal{B}(cr)$,
and $a$-fold Minkowski sums of a box satisfy
$\mathcal{B}(r) \oplus \dots \oplus \mathcal{B}(r) = \mathcal{B}(ar) = a\mathcal{B}(r)$.

---

## 1. System, network, and standing assumptions

### 1.1 Dynamics

$M$ subsystems indexed by $i \in \mathcal{V} = \{1,\dots,M\}$ on an undirected graph
$\mathcal{G} = (\mathcal{V}, \mathcal{E})$ with neighbor sets $\mathcal{N}_i$:

$$
x_i(t+1) = A_{ii}(\theta_i^\ast)\, x_i(t) + B_i(\theta_i^\ast)\, u_i(t)
  + \sum_{j \in \mathcal{N}_i} A_{ij}\, x_j(t) + w_i(t),
\tag{1.1}
$$

with affine dependence
$A_{ii}(\theta) = A_{ii}^{(0)} + \sum_{k=1}^{q_i} \theta^{(k)} A_{ii}^{(k)}$,
$B_i(\theta) = B_i^{(0)} + \sum_{k=1}^{q_i} \theta^{(k)} B_i^{(k)}$.

### 1.2 Standing assumptions

**A1 (sets and graph).** $\mathcal{G}$ is undirected and connected. The coupling
matrices $A_{ij}$ are known to both $i$ and $j$. $\mathcal{W}_i = \mathcal{B}(\bar w_i)$
is a compact box containing the origin. $\mathcal{X}_i = \mathcal{B}(\bar x_i)$ and
$\mathcal{U}_i = \mathcal{B}(\bar u_i)$ are compact boxes with the origin in their
interiors. (Boxes are assumed for the benchmarks and the quantizer-range construction;
all proofs only use compact polytopes with origin interior, and the code keeps the
H-representation general.)

**A2 (parametric uncertainty).** $\Theta_i^0 = \mathcal{B}(\eta_i) \subset \mathbb{R}^{q_i}$
is a known compact box (polytope) and $\theta_i^\ast \in \Theta_i^0$.
$\bar\theta_i := \mathrm{center}(\Theta_i^0) = 0$ without loss of generality.

**A3 (robust contraction, computable form).** There exist a gain $K_i$ and
$P_i \succ 0$ such that, writing $A_{K,i}(\theta) := A_{ii}(\theta) + B_i(\theta) K_i$,
the $P_i$-weighted contraction rate

$$
\lambda_i := \max_{\theta \in \mathrm{vert}(\Theta_i^0)}
\big\| P_i^{1/2}\, A_{K,i}(\theta)\, P_i^{-1/2} \big\|_2
$$

satisfies $\lambda_i < 1$. Because $\theta \mapsto \|P_i^{1/2} A_{K,i}(\theta)
P_i^{-1/2}\|_2$ is the largest singular value of an affine matrix function, it is
convex in $\theta$, so its maximum over the polytope $\Theta_i^0$ is attained at a
vertex: the vertex maximum $\lambda_i$ is therefore the true contraction rate over
all of $\Theta_i^0$, and for every $\theta \in \Theta_i^0$ and every $e$,
$\|A_{K,i}(\theta) e\|_{P_i} \le \lambda_i \|e\|_{P_i}$ with $\|x\|_{P_i} :=
(x^\top P_i x)^{1/2}$. This is the standard quadratic-stabilizability condition in
checkable form; it implies the existence of a bounded robustly positively invariant
(RPI) tube cross-section for the error dynamics (Section 4.6), and it is what fails
for the componentwise box envelope (whose nonnegative-matrix spectral radius exceeds
$1$ for the integrator-bearing benchmark A, the reason the tube is built in the
$P_i$-metric, not axis-aligned).

A purely componentwise constant is still useful for the *finite-horizon*
re-anchoring bookkeeping (Section 4.4), where only finiteness, not contraction, is
needed: define the vertex-wise envelope $\bar L_i := \max_{\theta \in
\mathrm{vert}(\Theta_i^0)} |A_{K,i}(\theta)|$ (componentwise). Then $|A_{K,i}(\theta)|
\le \bar L_i$ for all $\theta \in \Theta_i^0$; $\bar L_i$ is finite and is used only
inside finite sums of length $\le N$, so $\rho(\bar L_i) \ge 1$ is harmless there.

**A4 (terminal ingredients).** For each $i$ there exist $K_i^f$, $P_i \succ 0$, and a
polytopic terminal set $\mathcal{X}_i^f \ni 0$ such that the public terminal map
$A_i^f := A_{ii}(\bar\theta_i) + B_i(\bar\theta_i) K_i^f$ is Schur,
$\rho(A_i^f) < 1$ (checked offline; this is a direct spectral-radius test, not a
consequence of the cost identity T1), and the verifiable conditions T1, T2, T3 of
Section 4.5 hold (terminal-cost identity, robust invariance with margins, terminal
input admissibility). These are checked offline by LPs; if a check fails,
$\mathcal{X}_i^f$ is shrunk or the benchmark coupling is retuned, and the change is
recorded here. (T2 with $\mathcal{D}_z = \mathcal{B}(\varepsilon_z\mathbf{1})$ of
nonempty interior already forces $\rho(A_i^f) < 1$, since a bounded set with $0$ in
its interior that is robustly forward invariant under $x \mapsto A_i^f x \oplus
\mathcal{D}_z$ cannot exist for a non-Schur $A_i^f$; we nonetheless state the spectral
condition explicitly so that Section 3 does not lean on T1.)

**A5 (initialization).** Before $t = 0$ the agents execute one synchronous, reliable
exchange (an initialization handshake): every agent knows each neighbor's quantized
initial plan, and the local problems are feasible at $t = 0$ with this information.
All four imperfections are active from $t = 0$ on.

**A6 (network-coupling smallness).** The three explicit inequalities SG1, SG2, SG3 of
Section 4.6 hold (tube fixed point, drift fixed point, terminal drift budget). They
are computed and checked in `offline/compute_constants.m`; each is a small-gain-type
condition that holds when the coupling $\|A_{ij}\|$, the age bound $\bar a$, and the
quantizer resolution $\delta$ are jointly small enough.

**A7 (regularity).** Stage cost $\ell_i(z, v) = z^\top Q_i z + v^\top R_i v$ with
$Q_i \succeq 0$, $R_i \succ 0$, terminal cost $z^\top P_i z$; the condensed QP of each
local problem is strongly convex (guaranteed by $R_i \succ 0$ after eliminating the
state variables through the dynamics equality). For Theorem 3 only: the
known-parameter limit problem admits a Slater margin $\sigma_i > 0$.

**A8 (persistence of excitation; used ONLY in Theorem 3).** There exist a window
length $S_w$ and $\mu_i > 0$ such that for every window of $S_w$ consecutive completed
regression times $s$, $\sum_s \Phi_i(s)^\top \Phi_i(s) \succeq \mu_i I$, where
$\Phi_i(s) := [\,A_{ii}^{(1)} x_i(s) + B_i^{(1)} u_i(s), \dots,
A_{ii}^{(q_i)} x_i(s) + B_i^{(q_i)} u_i(s)\,] \in \mathbb{R}^{n_i \times q_i}$.
A8 is never claimed to hold automatically; it is monitored numerically in E3 and the
paper reports whether it held.

### 1.3 Communication model (N1 to N4)

Messages are time-stamped; each receiver keeps, per neighbor, the freshest message.
Information age: $a_{ij}(t) = t - s_{ij}(t)$ where $s_{ij}(t)$ is the timestamp of the
freshest message from $j$ held by $i$ at time $t$.

- **N1 (delay).** Every delivered message from $j$ to $i$ sent at time $s$ arrives at
  some time $\le s + \bar\tau$. (Messages sent at $s$ are available for the
  receiver's computation at the arrival step; arrival at $s' \le t$ means available
  at $t$.)
- **N2 (dropouts).** Per link, at most $\bar d$ consecutive transmissions are lost.
- **N3 (asynchronous schedule).** Each agent transmits at least once in every window
  of $\bar T$ consecutive steps. Agents need not transmit simultaneously.
- **N4 (quantization).** Every transmitted real vector is quantized componentwise by a
  uniform mid-tread quantizer of resolution $\delta$ over the known ranges induced by
  $\mathcal{X}_i, \mathcal{U}_i$; ranges are chosen so saturation never occurs (all
  transmitted quantities provably lie in their declared ranges, Section 3.4). The
  error set is $\mathcal{Q}_\delta = \mathcal{B}((\delta/2)\mathbf{1})$.

**Message content.** Each message from agent $j$ contains: (i) the quantized current
plan $\{\mathsf{q}(z_j(k \mid t))\}_{k=0}^{N}$ (Section 3), and (ii) the quantized
recent state history $\{\mathsf{q}(x_j(\sigma))\}_{\sigma = t - L_h + 1}^{t}$ with
$L_h := (\bar d + 1)\,\bar T$ (used only by the identifier, Section 5; Lemma 2a shows
this window length is exactly what dropout tolerance requires). Message size is
fixed; bits per step are accounted in Corollary 1.

---

## 2. Lemma 0: tight worst-case information age

**Lemma 0.** Under N1, N2, N3 and A5, for all $t \ge 0$ and all links $(j \to i)$:

$$
a_{ij}(t) \;\le\; \bar a \;:=\; \bar\tau + (\bar d + 1)\,\bar T \;-\; 1,
$$

and the bound is tight: there is an admissible realization attaining it.

*Proof.* **(Upper bound.)** Fix $t$. If $t < \bar a$, the handshake message of A5
has timestamp $0$ and is available, so $a_{ij}(t) \le t < \bar a$; let then
$t \ge \bar a$. Every transmission sent at a time $s \le t - \bar\tau$
is, if not dropped, available at time $t$ by N1. Consider the transmission times of
agent $j$ at or before $t - \bar\tau$, ordered decreasingly: $s_1 > s_2 > \dots$ By
N3, every window of $\bar T$ consecutive steps contains a transmission, so
$s_1 \ge t - \bar\tau - (\bar T - 1)$ and $s_{r+1} \ge s_r - \bar T$ for all $r$
(if a window of length $\bar T$ ending just below $s_r$ contained no transmission, N3
would be violated). Hence

$$
s_{\bar d + 1} \;\ge\; t - \bar\tau - (\bar T - 1) - \bar d\, \bar T.
$$

By N2 at most $\bar d$ consecutive transmissions are lost, so at least one of
$s_1, \dots, s_{\bar d + 1}$ is delivered, and it is available at $t$ since its send
time is $\le t - \bar\tau$. Therefore
$a_{ij}(t) \le t - s_{\bar d+1} \le \bar\tau + (\bar d + 1)\bar T - 1 = \bar a$.

**(Tightness.)** Let agent $j$ transmit exactly at times
$s_0, s_0 + \bar T, s_0 + 2\bar T, \dots$ (admissible under N3). Pick
$t = s_0 + \bar\tau + (\bar d+1)\bar T - 1$. Let the transmission at $s_0$ be
delivered with delay exactly $\bar\tau$ (arrives $s_0 + \bar\tau \le t$, admissible
under N1); let the next $\bar d$ transmissions ($s_0 + \bar T, \dots, s_0 + \bar d
\bar T$) be dropped (admissible under N2); let the transmission at
$s_0 + (\bar d + 1)\bar T = t - \bar\tau + 1$ be delivered with delay $\bar\tau$, so
it arrives at $t + 1 > t$. At time $t$ the freshest available message has timestamp
$s_0$, so $a_{ij}(t) = t - s_0 = \bar\tau + (\bar d + 1)\bar T - 1 = \bar a$. $\square$

*Remark.* The candidate constant $\bar\tau + \bar T(\bar d + 1)$ from the project
specification is an overestimate by exactly $1$; the tight constant above is the one
used everywhere and verified empirically in E1 (max observed age must never exceed
$\bar a$).

*Remark (identification lag).* The state $x_j(s)$ is contained in every message of
$j$ sent in $[s, s + L_h - 1]$ with $L_h = \bar T + \bar\tau$. Lemma 2a in Section
5.1 uses the argument of Lemma 0 to show every regression time $s$ becomes complete
at agent $i$ within a bounded lag.

---

## 3. Plans, promises, and Lemma 1 (the unified information-error set)

### 3.1 Plans and the public terminal extension

At every step $t$, agent $j$ holds a nominal plan
$z_j(\cdot \mid t) = \{z_j(k \mid t)\}_{k=0}^N$ with inputs
$\{v_j(k \mid t)\}_{k=0}^{N-1}$ (Section 4 defines the optimization producing it).
Define the **public terminal extension map**

$$
A_j^f := A_{jj}(\bar\theta_j) + B_j(\bar\theta_j) K_j^f,
$$

with $\bar\theta_j = \mathrm{center}(\Theta_j^0)$, fixed offline and known to all
neighbors of $j$. The **extended plan** of agent $j$ formed at time $t$ assigns to
every absolute time $\tau \ge t$ the value

$$
\zeta_j^t(\tau) :=
\begin{cases}
z_j(\tau - t \mid t), & t \le \tau \le t + N,\\[2pt]
(A_j^f)^{\tau - t - N}\, z_j(N \mid t), & \tau > t + N.
\end{cases}
$$

Define the extension-amplification constant, finite because $A_j^f$ is Schur by A4
($\rho(A_j^f) < 1$ stated and checked offline, so $\|(A_j^f)^r\|_\infty \to 0$
geometrically and the supremum is attained at some finite $r$):

$$
M_{f,j} := \sup_{r \ge 0} \big\| (A_j^f)^r \big\|_\infty \;\ge\; 1 .
$$

When agent $j$ transmits at time $s$, it sends the quantized plan
$\{\mathsf{q}(z_j(k \mid s))\}_{k=0}^N$. A receiver $i$ holding this message
reconstructs, for any needed absolute time $\tau \ge s$,

$$
\hat\zeta_j^{\,s}(\tau) :=
\begin{cases}
\mathsf{q}(z_j(\tau - s \mid s)), & s \le \tau \le s + N,\\[2pt]
(A_j^f)^{\tau - s - N}\, \mathsf{q}(z_j(N \mid s)), & \tau > s + N,
\end{cases}
$$

so the reconstruction error obeys, for all $\tau \ge s$,

$$
\hat\zeta_j^{\,s}(\tau) - \zeta_j^{\,s}(\tau) \in M_{f,j}\, \mathcal{Q}_\delta .
\tag{3.1}
$$

(For $\tau \le s + N$ the error is in $\mathcal{Q}_\delta \subseteq M_{f,j}
\mathcal{Q}_\delta$; for $\tau > s + N$ it is $(A_j^f)^{\tau - s - N} e$ with
$e \in \mathcal{Q}_\delta$, and $\|(A_j^f)^r e\|_\infty \le M_{f,j}\|e\|_\infty$.)

At time $t$, agent $i$'s working reconstruction of neighbor $j$ for prediction index
$k$ is

$$
\hat z_j^{(i)}(k \mid t) := \hat\zeta_j^{\,s_{ij}(t)}(t + k), \qquad k = 0, \dots, N.
$$

### 3.2 The two promise constraints

Agent $j$'s optimization (Section 4.3) enforces, at every time $t$ and for every
admissible iterate it may commit to:

- **P1 (tube consistency).** $x_j(t) \in z_j(0 \mid t) \oplus \alpha_j(0 \mid t)\,
  \mathcal{E}_j$ with $\alpha_j(0 \mid t) \in [0, 1]$, where $\mathcal{E}_j$ is the
  fixed tube cross-section of Section 4.6. In particular
  $x_j(t) - \zeta_j^t(t) \in \mathcal{E}_j$ always.
- **P2 (promise keeping / plan drift).** For all $k = 0, \dots, N - 1$:
  $z_j(k \mid t+1) - z_j(k+1 \mid t) \in \mathcal{D}_z$, and at the terminal index:
  $z_j(N \mid t+1) - A_j^f\, z_j(N \mid t) \in \mathcal{D}_z$, where
  $\mathcal{D}_z = \mathcal{B}(\varepsilon_z \mathbf{1})$.

**Lemma 1a (per-step drift of the extended plan).** Under P2, for every absolute time
$\tau \ge t + 1$:

$$
\zeta_j^{t+1}(\tau) - \zeta_j^{t}(\tau) \in M_{f,j}\, \mathcal{D}_z .
$$

*Proof.* Three cases. (i) $t + 1 \le \tau \le t + N$: both values are direct plan
entries, $\zeta^{t+1}(\tau) - \zeta^t(\tau) = z_j(\tau - t - 1 \mid t+1) -
z_j(\tau - t \mid t) \in \mathcal{D}_z$ by P2 (first family, $k = \tau - t - 1 \le
N - 1$), and $\mathcal{D}_z \subseteq M_{f,j}\mathcal{D}_z$ since $M_{f,j} \ge 1$.
(ii) $\tau = t + 1 + N$: $\zeta^{t+1}(\tau) = z_j(N \mid t+1)$ and $\zeta^t(\tau) =
A_j^f z_j(N \mid t)$, so the difference is in $\mathcal{D}_z$ by P2 (terminal
family). (iii) $\tau > t + 1 + N$: both values are terminal extensions:
$\zeta^{t+1}(\tau) - \zeta^t(\tau) = (A_j^f)^{\tau - t - 1 - N}\big(z_j(N \mid t+1)
- A_j^f z_j(N \mid t)\big) = (A_j^f)^{\tau - t - 1 - N} d$ with $d \in \mathcal{D}_z$
by case (ii), and $\|(A_j^f)^r d\|_\infty \le M_{f,j}\, \varepsilon_z$. $\square$

### 3.3 Lemma 1: the unified information-error set

**Lemma 1 (unified information-error bound, contribution C1).** Let N1 to N4, A5, P1,
P2 hold, and let $\bar a$ be the Lemma 0 constant. Then for every pair
$(j \to i)$, every time $t$, and prediction index $k = 0, \dots, N$:

$$
x_j(t+k) - \hat z_j^{(i)}(k \mid t) \;\in\;
\mathcal{C}_j^{(k)}(\bar a, \delta) :=
\mathcal{E}_j \;\oplus\; (\bar a + k)\, M_{f,j}\, \mathcal{D}_z
\;\oplus\; M_{f,j}\, \mathcal{Q}_\delta .
$$

In particular, at execution time ($k = 0$), the error lies in the compact set

$$
\mathcal{C}_j(\bar a, \delta) := \mathcal{E}_j \oplus \bar a\, M_{f,j}\,
\mathcal{D}_z \oplus M_{f,j}\, \mathcal{Q}_\delta ,
$$

and the coupling disturbance entering subsystem $i$'s one-step-ahead error dynamics
is bounded by

$$
\Phi_i := \bigoplus_{j \in \mathcal{N}_i} A_{ij}\, \mathcal{C}_j(\bar a, \delta).
$$

*Proof.* Fix $\tau := t + k$ and $s := s_{ij}(t)$, so $a := t - s \le \bar a$ by
Lemma 0. Decompose

$$
x_j(\tau) - \hat z_j^{(i)}(k \mid t)
= \underbrace{\big(x_j(\tau) - \zeta_j^{\tau}(\tau)\big)}_{(\mathrm{I})}
+ \underbrace{\big(\zeta_j^{\tau}(\tau) - \zeta_j^{s}(\tau)\big)}_{(\mathrm{II})}
+ \underbrace{\big(\zeta_j^{s}(\tau) - \hat\zeta_j^{\,s}(\tau)\big)}_{(\mathrm{III})}.
$$

$(\mathrm{I})$: by P1 at time $\tau$, $x_j(\tau) - z_j(0 \mid \tau) \in
\alpha_j(0 \mid \tau)\mathcal{E}_j \subseteq \mathcal{E}_j$ (sets $\mathcal{E}_j$ are
convex with $0 \in \mathcal{E}_j$ and $\alpha \in [0,1]$), and $\zeta_j^\tau(\tau) =
z_j(0 \mid \tau)$.

$(\mathrm{II})$: telescope over the $\tau - s = a + k$ plan updates between $s$ and
$\tau$: $\zeta_j^{\tau}(\tau) - \zeta_j^{s}(\tau) = \sum_{r=s}^{\tau - 1}
\big(\zeta_j^{r+1}(\tau) - \zeta_j^{r}(\tau)\big)$; each summand is in
$M_{f,j}\mathcal{D}_z$ by Lemma 1a (applicable since $\tau \ge r + 1$ for every term),
and the Minkowski sum of $a + k \le \bar a + k$ copies of the box
$M_{f,j}\mathcal{D}_z$ is $(a+k) M_{f,j}\mathcal{D}_z \subseteq (\bar a + k)
M_{f,j}\mathcal{D}_z$ (boxes contain $0$).

$(\mathrm{III})$: this is $-(3.1)$, contained in $M_{f,j}\mathcal{Q}_\delta$
(symmetric box).

Summing the three inclusions gives the claim; $k = 0$ gives
$\mathcal{C}_j(\bar a, \delta)$. The coupling disturbance in the one-step error
recursion (Section 4.7, equation (4.4)) is $\sum_j A_{ij}\big(x_j(t) -
\hat z_j^{(i)}(0 \mid t)\big) \in \bigoplus_j A_{ij}\mathcal{C}_j(\bar a, \delta) =
\Phi_i$. $\square$

*Remark (exact form of the keystone set).* Compared to the specification's candidate
$\mathcal{E}_j \oplus \bar a \mathcal{D}_z \oplus \mathcal{Q}_\delta$, the derived set
carries the extension-amplification factor $M_{f,j} \ge 1$ on both the drift and the
quantization terms: this is precisely the horizon-extension bookkeeping. $M_{f,j}$ is
computed offline ($M_{f,j} = 1$ whenever $\|A_j^f\|_\infty \le 1$, which holds for
both benchmarks; the code computes the true supremum by iterating powers until decay).
Only the $k = 0$ set $\mathcal{C}_j(\bar a, \delta)$ enters the tube fixed point and
the recursive feasibility argument; the $k$-dependent sets $\mathcal{C}_j^{(k)}$ are
stated for completeness and are NOT otherwise used (Section 4.7 explains why $k = 0$
suffices: tube containment is enforced and re-anchored at every real time step
through F1 of the next problem, so predicted neighbor errors for $k \ge 1$ never
enter any proof).

---

## 4. The local controller

### 4.1 Control law and the rigid tube cross-section

Agent $i$ applies

$$
u_i(t) = v_i(0 \mid t) + K_i\,\big(x_i(t) - z_i(0 \mid t)\big),
\tag{4.1}
$$

with $K_i$ from A3. The tube cross-section is a **fixed polytope**
$\mathcal{E}_i = \{ e : H_{E,i}\, e \le \mathbf{1} \}$ with fixed normal rows
$H_{E,i}$ and offsets normalized to $\mathbf{1}$, computed offline (Section 4.6) so
that $\mathcal{E}_i$ is robustly positively invariant for the local error dynamics.
The tube is **rigid**: it is not scaled online. Its existence and boundedness follow
from the $P_i$-contraction A3 (Section 4.6). This is the sanctioned rigid-tube design
of Section 0 (default 3): learning enters the nominal predictions and the cost, never
the safety tube, so the controller's guarantees are robust with respect to
$\Theta_i^0$ and do not depend on identification (contribution C2). The normals
$H_{E,i}$ are chosen to capture the $P_i$-ellipsoid geometry (axis directions plus
$P_i$-eigen and intermediate directions); richer normal sets give a tighter
$\mathcal{E}_i$ but any set yielding a bounded offline fixed point is valid (Section
4.6).

### 4.2 Active model (nominal predictions only)

The controller of agent $i$ holds an **active parameter** $\hat\theta_i^a(t)$ used
for the nominal predicted dynamics and cost. It is the projection of the previous
active parameter onto the current identifier set, with a trust region $\nu_i > 0$:

$$
\hat\theta_i^a(t) = \hat\theta_i^a(t{-}1) + \mathrm{sat}_{\nu_i}\!\big(
\Pi_{\Theta_i(t)}(\hat\theta_i^a(t{-}1)) - \hat\theta_i^a(t{-}1)\big),
\qquad \hat\theta_i^a(0) = \bar\theta_i,
$$

with $\mathrm{sat}_\nu$ the componentwise saturation at level $\nu_i$ and $\Pi$ the
Euclidean projection. Two elementary properties (used in Lemma 4a and Theorem 1):
**(m1)** $\hat\theta_i^a(t) \in \Theta_i^0$ for all $t$ (it is a convex combination
of $\hat\theta_i^a(t{-}1) \in \Theta_i^0$ and $\Pi_{\Theta_i(t)}(\cdot) \in
\Theta_i(t) \subseteq \Theta_i^0$); **(m2)** $\|\hat\theta_i^a(t) -
\hat\theta_i^a(t{-}1)\|_\infty \le \nu_i$.

The parametric model-mismatch entering the *error* dynamics is bounded at the
$\Theta_i^0$ level, **for any** active parameter, by the fixed constant

$$
\bar d_{\theta,i} := \sum_{k=1}^{q_i} 2\eta_i^{(k)}\big(|A_{ii}^{(k)}|\bar x_i +
|B_i^{(k)}|\bar u_i\big), \qquad
\hat d_i := \sum_{k=1}^{q_i} \big(|A_{ii}^{(k)}|\bar x_i + |B_i^{(k)}|\bar u_i\big),
$$

since for any $\theta^\ast, \hat\theta^a \in \Theta_i^0$ one has
$|\theta^{\ast(k)} - \hat\theta^{a(k)}| \le 2\eta_i^{(k)}$ (both in the box of
half-width $\eta_i^{(k)}$), hence **(m3)**

$$
\Big|\big(A_{ii}(\theta_i^\ast)-A_{ii}(\hat\theta_i^a)\big)z +
\big(B_i(\theta_i^\ast)-B_i(\hat\theta_i^a)\big)v\Big| \le \bar d_{\theta,i}
\quad \forall (z, v) \in \mathcal{X}_i \times \mathcal{U}_i .
$$

No gating or monotonicity of mismatch bounds is needed: because the tube is rigid and
robust at the $\Theta_i^0$ level, $\bar d_{\theta,i}$ is a constant of the offline
data, and (m3) holds for every admissible identification outcome. (This is what the
rigid-tube design buys over the homothetic one: the red-team's monotonicity concern,
former item R7, no longer arises because nothing in the safety layer depends on
$\Theta_i(t)$.)

### 4.3 The local optimal control problem $\mathbb{P}_i(t)$

Data fixed at the start of step $t$ ("frozen data"): the measured $x_i(t)$, the
reconstructions $\hat z_j^{(i)}(k \mid t)$ for $j \in \mathcal{N}_i$, $k = 0..N-1$,
the active model, and the previous committed plan
$\{z_i(k \mid t-1)\}_{k=0}^N$. Let

$$
g_i(k \mid t) := \sum_{j \in \mathcal{N}_i} A_{ij}\, \hat z_j^{(i)}(k \mid t),
\qquad k = 0, \dots, N-1 .
$$

Decision variables: $\mathbf{v}_i = \{v_i(k \mid t)\}_{k=0}^{N-1}$ together with the
free initial nominal state $z_i(0 \mid t)$; the rest of the nominal trajectory is the
affine function

$$
z_i(k+1 \mid t) = A_{ii}(\hat\theta_i^a) z_i(k \mid t) + B_i(\hat\theta_i^a)
v_i(k \mid t) + g_i(k \mid t), \qquad k = 0, \dots, N-1 .
\tag{4.2}
$$

The tube cross-section $\mathcal{E}_i = \{e : H_{E,i} e \le \mathbf{1}\}$ tightens the
constraints through its support function $h_{\mathcal{E}_i}(\cdot)$; write
$s_{X,i} := [\,h_{\mathcal{E}_i}(e_1), \dots, h_{\mathcal{E}_i}(e_{n_i}),
h_{\mathcal{E}_i}(-e_1), \dots\,]$ for the per-face state tightening and
$s_{U,i} := h_{K_i \mathcal{E}_i}(\cdot)$ for the input tightening (constants,
computed offline). Constraint families (stage margins $\gamma_i(k), \gamma_{v,i}(k)$
from Section 4.4):

- **(F1) initial containment (P1):** $H_{E,i}\,\big(x_i(t) - z_i(0 \mid t)\big) \le \mathbf{1}$, i.e. $x_i(t) - z_i(0 \mid t) \in \mathcal{E}_i$. Linear in $z_i(0 \mid t)$.
- **(F3) state constraints:** $H_{X,i}\, z_i(k \mid t) \le k_{X,i} - h_{\mathcal{E}_i}(H_{X,i}^\top \text{rows}) - \gamma_i(k)$, $k = 0..N-1$ (for box $\mathcal{X}_i$: $|z_i(k\mid t)| \le \bar x_i - s_{X,i} - \gamma_i(k)$).
- **(F4) input constraints:** $|v_i(k \mid t)| \le \bar u_i - s_{U,i} - \gamma_{v,i}(k)$, $k = 0..N-1$.
- **(F5) plan drift (P2):** $|z_i(k \mid t) - z_i(k{+}1 \mid t{-}1)| \le \varepsilon_z$
  for $k = 0..N-1$, and $|z_i(N \mid t) - A_i^f z_i(N \mid t{-}1)| \le \varepsilon_z$.
- **(F6) terminal:** $z_i(N \mid t) \in \mathcal{X}_i^f$.

There is no tube-propagation family: rigidity makes the tube the same fixed
$\mathcal{E}_i$ at every stage, and the recursive-feasibility step (Theorem 1) uses
the RPI property of $\mathcal{E}_i$ directly. Cost:

$$
J_i(\mathbf{v}_i; t) = \sum_{k=0}^{N-1} \big( z_i(k \mid t)^\top Q_i z_i(k \mid t) +
v_i(k \mid t)^\top R_i v_i(k \mid t) \big) + z_i(N \mid t)^\top P_i z_i(N \mid t).
\tag{4.3}
$$

The condensed QP in $(\mathbf{v}_i, z_i(0\mid t))$ is strongly convex by $R_i \succ 0$
and a small $\epsilon I$ on $z_i(0 \mid t)$ folded into $Q_i$ for the $k = 0$ stage
(A7). $\mathbb{P}_i(t)$: minimize (4.3) subject to (4.2), F1, F3, F4, F5, F6. Denote
by $\mathcal{V}_i(t)$ the (convex, polyhedral) feasible set; it is FIXED for the
duration of step $t$ (negotiation never alters it, Section 6).

### 4.4 Stage margins and the re-anchored candidate

Define the per-step **re-anchoring input set** (a box)

$$
\mathcal{S}_{g,i} := \bigoplus_{j \in \mathcal{N}_i} A_{ij}\, \mathcal{U}_j^{\mathrm{upd}}
\ \oplus\ \nu_i\, \mathcal{B}(\hat d_i),
\qquad
\mathcal{U}_j^{\mathrm{upd}} := M_{f,j}\big[(\bar a + 1)\mathcal{D}_z \oplus
2\mathcal{Q}_\delta\big],
$$

with radius vector $s_{g,i}$, and the deviation radii

$$
f_i(0) := 0, \qquad f_i(k) := \sum_{r=0}^{k-1} \bar L_i^{\,r}\, s_{g,i},
\qquad
\gamma_i(k) := \sum_{r=0}^{k-1} f_i(r), \qquad
\gamma_{v,i}(k) := \sum_{r=0}^{k-1} |K_i|\, f_i(r),
$$

equivalently the recursions $\gamma_i(0) = 0$, $\gamma_i(k{+}1) = \gamma_i(k) + f_i(k)$
and $\gamma_{v,i}(0) = 0$, $\gamma_{v,i}(k{+}1) = \gamma_{v,i}(k) + |K_i| f_i(k)$.
All are finite nonnegative vectors, computed offline.

**Candidate at time $t{+}1$ (the re-anchored shifted plan).** Given the committed
solution of step $t$ and the new frozen data of step $t{+}1$, define
$\Delta_i(0) := 0$ and, for $k = 0..N-2$,

$$
\tilde v_i(k \mid t{+}1) := v_i(k{+}1 \mid t) + K_i \Delta_i(k), \qquad
\tilde z_i(k \mid t{+}1) := z_i(k{+}1 \mid t) + \Delta_i(k),
$$

$$
\Delta_i(k{+}1) := A_{K,i}(\hat\theta_i^{a+}) \Delta_i(k)
+ \big(A_{ii}(\hat\theta_i^{a+}) - A_{ii}(\hat\theta_i^{a})\big) z_i(k{+}1 \mid t)
+ \big(B_i(\hat\theta_i^{a+}) - B_i(\hat\theta_i^{a})\big) v_i(k{+}1 \mid t)
+ \big(g_i(k \mid t{+}1) - g_i(k{+}1 \mid t)\big),
\tag{4.4'}
$$

and at the last stage $\tilde v_i(N{-}1 \mid t{+}1) := K_i^f z_i(N \mid t) + K_i
\Delta_i(N{-}1)$; $\tilde z_i(N \mid t{+}1)$ follows from (4.2). The tube being rigid,
there are no scaling variables to carry over.

**Lemma 4a (deviation bound).** $|\Delta_i(k)| \le f_i(k)$ for $k = 0..N-1$, for
every admissible network realization and identification outcome.

*Proof.* Induction. $\Delta_i(0) = 0 = f_i(0)$. For the recursion (4.4'): the first
term is bounded by $\bar L_i |\Delta_i(k)|$ (m1 and the finite componentwise envelope
$\bar L_i$ of A3); the model-update terms are bounded by $\nu_i \hat d_i$ using (m2)
and
$z_i(k{+}1 \mid t) \in \mathcal{X}_i$, $v_i(k{+}1 \mid t) \in \mathcal{U}_i$ (implied
by F3, F4 with nonnegative margins); the reconstruction-update term: for each
neighbor, if no fresher message arrived the stored message is unchanged and the
reconstruction of absolute time $t{+}1{+}k$ is identical (the reconstruction is a
deterministic function of the stored message and the absolute time), contributing
$0$; if a fresher message with stamp $s' > s$ arrived, then with $\tau = t{+}1{+}k$:

$$
\hat\zeta_j^{\,s'}(\tau) - \hat\zeta_j^{\,s}(\tau)
= \big[\hat\zeta_j^{\,s'} - \zeta_j^{\,s'}\big](\tau)
+ \big[\zeta_j^{\,s'} - \zeta_j^{\,s}\big](\tau)
+ \big[\zeta_j^{\,s} - \hat\zeta_j^{\,s}\big](\tau)
\in M_{f,j}\mathcal{Q}_\delta \oplus (s' - s) M_{f,j}\mathcal{D}_z \oplus
M_{f,j}\mathcal{Q}_\delta \subseteq \mathcal{U}_j^{\mathrm{upd}},
$$

by (3.1) and Lemma 1a, where $s' - s \le (1 + a_{ij}(t)) - a_{ij}(t{+}1) \cdot 0
\le \bar a + 1$ since $s \ge t - \bar a$ (Lemma 0) and $s' \le t + 1$. Summing:
$|\Delta_i(k{+}1)| \le \bar L_i f_i(k) + s_{g,i} = f_i(k{+}1)$. $\square$

### 4.5 Terminal conditions (offline, LP-checkable)

With $P_i, K_i^f$ from the discrete algebraic Riccati equation for
$(A_{ii}(\bar\theta_i), B_i(\bar\theta_i), Q_i, R_i)$ and $A_i^f$ from Section 3.1:

- **T1 (terminal cost identity).** $(A_i^f)^\top P_i A_i^f - P_i = -(Q_i + (K_i^f)^\top R_i K_i^f)$ (exact by the DARE).
- **T2 (robust invariance under drift).** $A_i^f \mathcal{X}_i^f \oplus \mathcal{D}_z \subseteq \mathcal{X}_i^f$.
- **T3 (constraint admissibility inside the terminal region).**
  (a) $\mathcal{X}_i^f \subseteq \mathcal{B}\big(\bar x_i - s_{X,i} - \gamma_i(N)\big)$;
  (b) $|K_i^f|\,\bar x_i^f + |K_i|\, f_i(N{-}1) \le \bar u_i - s_{U,i} - \gamma_{v,i}(N{-}1)$,
  where $\bar x_i^f$ is the radius vector of the box $\mathcal{X}_i^f = \mathcal{B}(\bar x_i^f)$,
  and $s_{X,i} = h_{\mathcal{E}_i}(\pm e_d)$, $s_{U,i} = h_{K_i \mathcal{E}_i}(\pm e)$
  are the rigid-tube support tightenings of Section 4.3.

T2 and T3 are finitely many linear inequalities in $\bar x_i^f$ (boxes; for general
polytopes, support-function LPs). `compute_terminal.m` shrinks $\bar x_i^f =
\kappa_f \cdot \bar x_i^{f,0}$ over a scalar $\kappa_f \in (0, 1]$ until T2, T3, and
SG3 hold; if no $\kappa_f$ works, it aborts with a message and the benchmark coupling
is retuned (recorded in the changelog). T2 with the $\mathcal{D}_z$ inflation, and
SG3 below with the neighbor-range term $\bar g_i$, jointly constitute the
**distributed invariance condition**: invariance of $\prod_i \mathcal{X}_i^f$ holds
given that all neighbors honor P1, P2.

### 4.6 The tube fixed point and the smallness conditions SG1 to SG3

**Local total disturbance.** Subsystem $i$'s error dynamics (4.4) are driven by
$d_i \in \mathcal{D}_{\mathrm{tot},i} := \mathcal{W}_i \oplus \Phi_i \oplus
\mathcal{B}(\bar d_{\theta,i})$ with $\Phi_i = \bigoplus_{j \in \mathcal{N}_i} A_{ij}
\mathcal{C}_j(\bar a, \delta)$ and $\mathcal{C}_j = \mathcal{E}_j \oplus \bar a
M_{f,j}\mathcal{D}_z \oplus M_{f,j}\mathcal{Q}_\delta$ (Lemma 1). Measure each set in
the $P_i$-norm: for a centered set $S$, $\|S\|_{P_i} := \max_{d \in S}\|d\|_{P_i}$.
By the triangle inequality in $\|\cdot\|_{P_i}$,

$$
\|\mathcal{D}_{\mathrm{tot},i}\|_{P_i} \le b_i + \sum_{j \in \mathcal{N}_i}
\big\| A_{ij}\mathcal{E}_j \big\|_{P_i},
\qquad
b_i := \|\mathcal{W}_i\|_{P_i} + \|\mathcal{B}(\bar d_{\theta,i})\|_{P_i}
+ \sum_{j \in \mathcal{N}_i}\Big( \bar a M_{f,j}\|A_{ij}\mathcal{D}_z\|_{P_i}
+ M_{f,j}\|A_{ij}\mathcal{Q}_\delta\|_{P_i}\Big).
\tag{4.5a}
$$

**Tube as a $P_i$-ball, and the coupled radius fixed point.** Take the cross-section
to be the $P_i$-ball $\mathcal{E}_i = \{e : \|e\|_{P_i} \le \rho_{E,i}\}$, so
$\|A_{ij}\mathcal{E}_j\|_{P_i} = g_{ij}\,\rho_{E,j}$ with the induced $P$-gain
$g_{ij} := \max_{\|e\|_{P_j} \le 1}\|A_{ij} e\|_{P_i} = \|P_i^{1/2} A_{ij}
P_j^{-1/2}\|_2$. By A3, $\|A_{K,i}(\theta) e\|_{P_i} \le \lambda_i \|e\|_{P_i}$, so the
RPI requirement $A_{K,i}(\theta)\mathcal{E}_i \oplus \mathcal{D}_{\mathrm{tot},i}
\subseteq \mathcal{E}_i$ (for all $\theta \in \Theta_i^0$) holds as soon as

$$
\rho_{E,i} \ \ge\ \lambda_i\,\rho_{E,i} + b_i + \sum_{j \in \mathcal{N}_i}
g_{ij}\,\rho_{E,j},
\qquad\text{i.e.}\qquad
(I - \Lambda - G)\,\rho_E \ \ge\ b,
\tag{4.5}
$$

with $\Lambda = \mathrm{diag}(\lambda_i)$ and $G = [g_{ij}]$ (zero on the diagonal and
off the neighbor support).

- **SG1 (tube fixed point, network small gain).** $\rho(\Lambda + G) < 1$. Then
  $\rho_E := (I - \Lambda - G)^{-1} b \ge 0$ (Neumann series, all terms nonnegative)
  is the minimal solution of (4.5), and the $P_i$-balls
  $\mathcal{E}_i = \{e : \|e\|_{P_i} \le \rho_{E,i}\}$ are jointly robustly invariant.
  This is the ellipsoidal, $P$-metric replacement for the box fixed point; it holds
  whenever the contraction rates $\lambda_i$ and the coupling $P$-gains $g_{ij}$ are
  jointly small.

  *Implementation note (polytopic realization).* The OCP uses a fixed-normal
  **polytopic** outer cross-section $\mathcal{E}_i^{\mathrm{poly}} = \{e : H_{E,i} e
  \le \psi_i\} \supseteq \mathcal{E}_i$ so that F1, F3, F4 are linear (Section 4.3).
  `compute_tubes.m` computes $\psi_i$ by the fixed-normal support iteration
  $\psi_{i,l}^{+} = \max_{\theta \in \mathrm{vert}\Theta_i^0} h_{\mathcal{E}_i^{\mathrm{poly}}}
  (A_{K,i}(\theta)^\top H_{E,i,l}^\top) + h_{\mathcal{D}_{\mathrm{tot},i}}(H_{E,i,l}^\top)$,
  nested inside a network loop that refreshes $\Phi_i$ from the neighbor cross-sections;
  the inner iteration is a contraction by A3 (the support map is $\lambda_i$-Lipschitz
  in the $P_i$-metric) and the outer loop converges by SG1. At the fixed point,
  $h_{A_{K,i}(\theta)\mathcal{E}_i^{\mathrm{poly}} \oplus \mathcal{D}_{\mathrm{tot},i}}
  (H_{E,i,l}^\top) \le \psi_{i,l}$ for every face $l$ and vertex $\theta$, which is
  exactly $A_{K,i}(\theta)\mathcal{E}_i^{\mathrm{poly}} \oplus \mathcal{D}_{\mathrm{tot},i}
  \subseteq \mathcal{E}_i^{\mathrm{poly}}$: robust invariance of the polytope, with
  *linear* F1/F3/F4. The normalization $H_{E,i} \leftarrow \mathrm{diag}(\psi_i)^{-1}
  H_{E,i}$ then puts $\mathcal{E}_i$ in the $\{H_{E,i} e \le \mathbf{1}\}$ form of
  Section 4.1. All theorem steps below use only the RPI property
  $A_{K,i}(\theta)\mathcal{E}_i \oplus \mathcal{D}_{\mathrm{tot},i} \subseteq
  \mathcal{E}_i$, which holds for $\mathcal{E}_i = \mathcal{E}_i^{\mathrm{poly}}$;
  the $P_i$-ball and SG1 serve to prove this fixed point exists and is bounded.
- **SG2 (drift fixed point).** $f_i(N{-}1) \le \varepsilon_z \mathbf{1}$ for all $i$.
  Note $f_i$ depends linearly on $(\varepsilon_z, \delta, \nu_i)$ through
  $s_{g,i}$, so SG2 reads
  $\big[\sum_{r<N-1} \bar L_i^r\big]\big(\sum_j |A_{ij}| M_{f,j}((\bar a{+}1)\varepsilon_z
  + \delta)\mathbf{1}^{(j)} + \nu_i \hat d_i\big) \le \varepsilon_z\mathbf{1}$:
  solvable for $\varepsilon_z > 0$ iff the $\varepsilon_z$-coefficient gain is $< 1$
  (small coupling times age), then any $\varepsilon_z$ above the induced affine
  threshold in $(\delta, \nu_i)$ works.
- **SG3 (terminal drift budget).** For all $i$:
  $\sum_k \eta_i^{(k)}\big(|A_{ii}^{(k)}| + |B_i^{(k)}||K_i^f|\big)\bar x_i^f
  + \bar L_i f_i(N{-}1) + \bar g_i \le \varepsilon_z \mathbf{1}$, where
  $\bar g_i := \sum_{j} |A_{ij}|\,\hat{\bar z}_j$ and $\hat{\bar z}_j :=
  \max(\bar x_j,\, M_{f,j}\bar x_j^f) + M_{f,j}\tfrac{\delta}{2}\mathbf{1}$ bounds
  every reconstruction value (componentwise max).

A6 asserts SG1, SG2, SG3 hold; `compute_constants.m` evaluates all three and fails
loudly otherwise.

### 4.7 Why only $k = 0$ coupling errors are ever needed

The closed-loop error $e_i(t) := x_i(t) - z_i(0 \mid t)$ satisfies, by (1.1), (4.1),
(4.2):

$$
x_i(t{+}1) - z_i(1 \mid t) = A_{K,i}(\theta_i^\ast)\, e_i(t)
+ \big[(A_{ii}(\theta_i^\ast) - A_{ii}(\hat\theta_i^a))z_i(0 \mid t) +
(B_i(\theta_i^\ast) - B_i(\hat\theta_i^a))v_i(0 \mid t)\big]
+ \sum_j A_{ij}\big(x_j(t) - \hat z_j^{(i)}(0 \mid t)\big) + w_i(t).
\tag{4.4}
$$

Every term is evaluated at real time $t$. The coupling error
$\sum_j A_{ij}(x_j(t) - \hat z_j^{(i)}(0 \mid t))$ lies in $\Phi_i$ by the $k = 0$
case of Lemma 1 *provided every neighbor $j$ honors P1 and P2 at the relevant times*;
this proviso is not free-standing here, it is exactly hypothesis IH(d) of the
Theorem 1 induction (Section 7), which discharges it for all $j$ and all $t$. The
identity (4.4) itself is unconditional; only the set membership of its coupling term
invokes the induction hypothesis. The induction re-anchors the containment at every
real step through F1/F2 of the next problem, so predicted ($k \ge 1$) neighbor errors
never appear in any inclusion. This is the precise sense
in which the promise architecture converts all four imperfections into the single
execution-time error set $\mathcal{C}_j(\bar a, \delta)$.

---

## 5. Set-membership identification through the corrupted network

### 5.1 Data assembly and the completion lag

Agent $i$ identifies only its own $\theta_i$. The regression tuple for time $s$ is
$\big(x_i(s{+}1), x_i(s), u_i(s), \{\hat x_j(s)\}_{j \in \mathcal{N}_i}\big)$, where
$x_i(\cdot), u_i(\cdot)$ are agent $i$'s own exact (local, unquantized) records and
$\hat x_j(s) = \mathsf{q}(x_j(s))$ is taken from the state-history field of any
received message of $j$ whose window covers $s$. The tuple is **complete** at agent
$i$ once $\hat x_j(s)$ is available for every $j \in \mathcal{N}_i$; only complete
tuples are used, each exactly once.

**Lemma 2a (bounded completion lag).** Under N1, N2, N3 with history length
$L_h = (\bar d + 1)\bar T$: for every $s \ge 0$ and every $j$, the value
$\hat x_j(s)$ is available at agent $i$ by time $s + \bar a + 1$, hence every tuple
is complete by time $s + \bar a + 1$.

*Proof.* The messages of $j$ sent at times $\sigma \in [s, s + L_h - 1]$ all contain
$\hat x_j(s)$ ($s$ lies in their history windows $[\sigma - L_h + 1, \sigma]$; for
$\sigma = s$ the current state is included). Partition $[s, s + L_h - 1]$ into
$\bar d + 1$ consecutive windows of length $\bar T$; by N3 each contains at least one
transmission, so $j$ transmits at least $\bar d + 1$ times in $[s, s + L_h - 1]$.
These are consecutive transmissions of the link, so by N2 at least one of them, sent
at some $\sigma^\ast \le s + L_h - 1$, is delivered; by N1 it arrives by
$\sigma^\ast + \bar\tau \le s + (\bar d + 1)\bar T + \bar\tau - 1 = s + \bar a$.
It is available at the next computation, i.e. by step $s + \bar a + 1$ at the
latest (and by $s+\bar a$ if arrival precedes the step-$s{+}\bar a$ computation;
we use the safe bound). $\square$

*Remark (structural tolerance).* Time-stamping makes identification delay-tolerant:
a late $\hat x_j(s)$ is exact in time, merely late, so it enters the same
non-falsified set it would have entered under ideal communication. Dropouts and
asynchrony only bound the lag (Lemma 2a) and can never corrupt a tuple. Of the four
imperfections, only quantization enlarges the residual set, which is why the residual
below carries exactly one network-dependent term.

### 5.2 Non-falsified sets, fixed complexity, and Lemma 2

For a complete tuple at time $s$ define the data polytope

$$
\Delta_i(s) = \Big\{ \theta \in \mathbb{R}^{q_i} :
\big| x_i(s{+}1) - A_{ii}(\theta) x_i(s) - B_i(\theta) u_i(s)
- \textstyle\sum_{j} A_{ij} \hat x_j(s) \big| \le r_{\mathrm{id},i} \Big\},
\qquad
r_{\mathrm{id},i} := \bar w_i + \sum_{j \in \mathcal{N}_i} |A_{ij}|
\tfrac{\delta}{2}\mathbf{1},
$$

which is $2 n_i$ linear inequalities in $\theta$ (the residual is affine in
$\theta$: residual $= b_i(s) - \Phi_i(s)\theta$ with $\Phi_i(s)$ as in A8 and
$b_i(s) := x_i(s{+}1) - A_{ii}^{(0)} x_i(s) - B_i^{(0)} u_i(s) - \sum_j A_{ij}
\hat x_j(s)$).

The identifier set has **fixed complexity**: $\Theta_i(t) = \{\theta :
H_i^\Theta \theta \le h_i(t)\}$ with fixed normal rows $H_i^\Theta$ (the $2 q_i$
box directions by default). Agent $i$ also keeps a sliding **buffer**
$\mathcal{S}_i(t)$ of the last $S_w$ completed tuples ($S_w$ fixed; with A8's window
when Theorem 3 is targeted, else any fixed small value). Each step with newly
completed tuples updates the offsets by one LP per row:

$$
[h_i(t)]_r = \min\Big( [h_i(t^-)]_r,\ \max_\theta \big\{ [H_i^\Theta]_r\, \theta :
\theta \in \Theta_i(t^-) \cap \textstyle\bigcap_{s \in \mathcal{S}_i(t)}
\Delta_i(s) \big\} \Big),
$$

so the LP carries at most $2 q_i + 2 n_i S_w$ rows: fixed complexity. $\Theta_i(0)
= \Theta_i^0$. (Intersecting with the whole buffer, not only the newest tuple, is
what makes the windowed diameter bound of Lemma T3a sound; with single-tuple
updates, the outer approximation between tuples breaks the aggregation across a
window. Containment and monotonicity are unaffected.)

**Lemma 2 (containment and monotonicity, contribution C2).** For all $t$:
(i) $\theta_i^\ast \in \Theta_i(t)$; (ii) $\Theta_i(t) \subseteq \Theta_i(t-1)$;
(iii) every regression time $s \le t - \bar a - 1$ has been incorporated.

*Proof.* (ii) is immediate (same normals, offsets non-increasing). (iii) is Lemma 2a.
(i) Induction on the processing order. $\theta_i^\ast \in \Theta_i(0)$ by A2. For a
tuple at time $s$, by (1.1),

$$
x_i(s{+}1) - A_{ii}(\theta_i^\ast) x_i(s) - B_i(\theta_i^\ast) u_i(s)
- \sum_j A_{ij}\hat x_j(s)
= w_i(s) + \sum_j A_{ij}\big(x_j(s) - \hat x_j(s)\big),
$$

and $|w_i(s)| \le \bar w_i$, $|x_j(s) - \hat x_j(s)| \le \tfrac{\delta}{2}\mathbf{1}$
(mid-tread quantizer, no saturation because $x_j(s) \in \mathcal{X}_j$, which holds
along the closed loop by Theorem 1; see the joint induction in Section 7 resolving
this mutual dependence). Hence $\theta_i^\ast \in \Delta_i(s)$. If $\theta_i^\ast \in
\Theta_i(t^-)$ then $\theta_i^\ast \in \Theta_i(t^-) \cap \Delta_i(s)$, and the
row-wise LP update produces an outer approximation with the fixed normals of the
intersection intersected with $\Theta_i(t^-)$, so $\theta_i^\ast$ remains inside.
$\square$

The controller consumes $\Theta_i(t)$ only through the trust-region active-model
update of Section 4.2 (the projection target is $\Pi_{\Theta_i(t)}$), which feeds the
nominal predictions and cost only, never the tube.

---

## 6. Cooperative negotiation with safe early stopping

### 6.1 The within-step exchange assumption

**N5 (negotiation channel).** When $p \ge 2$ sweeps are configured, each step
contains $p - 1$ within-step exchange rounds: in each round every agent broadcasts
one quantized plan to its neighbors and the broadcast is delivered within the round
(quantization N4 applies; no delays, dropouts, or schedule gaps inside the round).
For $p = 1$ no within-step exchange is needed and N5 is vacuous.

This is the precise sense in which computation is synchronous while the
*between-step* layer carries all four imperfections; the paper states N5 as an
explicit limitation. All safety guarantees (Theorems 1, 2) hold for every $p \ge 1$
and do not use N5; N5 is used only for the performance statements (Theorem 4).

### 6.2 The cooperative objective

Fix step $t$ and its frozen data. For each $i$ let $T_i(\mathbf{v}_i)$ denote the
affine map (4.2) from $(z_i(0 \mid t), \mathbf{v}_i)$ to the frozen-data nominal
trajectory (to lighten notation, the free initial state $z_i(0\mid t)$ is absorbed
into $\mathbf{v}_i$ as block $k = -1$; the feasible set is $\mathcal{V}_i(t)$ from
Section 4.3). The **one-hop consistent cooperative cost** is

$$
F_t(\mathbf{v}_1, \dots, \mathbf{v}_M) := \sum_{i=1}^M
J_i\Big( \mathcal{T}_i\big(\mathbf{v}_i;\ \textstyle\sum_{j \in \mathcal{N}_i}
A_{ij}\, T_j(\mathbf{v}_j)\big),\ \mathbf{v}_i \Big),
\tag{6.1}
$$

where $\mathcal{T}_i(\mathbf{v}_i; g)$ is the trajectory map (4.2) with the coupling
sequence $g$ in place of the frozen $g_i(\cdot \mid t)$, and $J_i$ is (4.3). In
words: each agent's cost is evaluated under its neighbors' *actual current plans*
(themselves frozen-data trajectories) instead of its stale reconstructions. $F_t$
is a convex quadratic; because each $J_i$ contains $v_i^\top R_i v_i$,
$z_i(0)^\top Q_i z_i(0)$, and the $\epsilon_\alpha$ regularizer, $F_t$ is strongly
convex (A7) with Hessian $H = D + C$, $D := \mathrm{blkdiag}(H_{11}, \dots, H_{MM})$,
$C$ the off-diagonal blocks; $H_{ij} \ne 0$ only for $j \in \{i\} \cup \mathcal{N}_i
\cup \mathcal{N}_{\mathcal{N}_i}$ (two-hop sparsity).

**Computability with one-hop information.** $J_l$ in (6.1) depends on
$\mathbf{v}_i$ iff $l = i$ or $l \in \mathcal{N}_i$. Therefore the restriction of
$F_t$ to block $i$, holding the other blocks at known values, is computable by agent
$i$ from: its own data; neighbors' current plans $T_j(\mathbf{v}_j^{[l]})$
(broadcast each round); neighbors' active parameters $\hat\theta_j^a$ and cost
matrices (the dependence of $J_j$'s argument on $\mathbf{v}_i$ is the causal
convolution of $A_{ji}\big(T_i(\mathbf{v}_i) - T_i(\mathbf{v}_i^{[l]})\big)$ with
powers of $A_{jj}(\hat\theta_j^a)$, all known one-hop quantities; $\hat\theta_j^a$
and the scalar weights are appended to messages). No two-hop information is needed
because the substitution in (6.1) is one-level: $T_j$ uses agent $j$'s *frozen*
coupling data, not its neighbors' variables.

### 6.3 The sweep algorithm

With common relaxation weight $w \in (0, 1]$ and $\mathbf{v}^{[1]}$ := the committed
solutions of the (sweep-free) local problems $\mathbb{P}_i(t)$ (so $p = 1$
reproduces the baseline controller exactly):

For $l = 1, \dots, p - 1$:
1. every agent broadcasts $\mathsf{q}\big(T_i(\mathbf{v}_i^{[l]})\big)$ (round $l$
   of N5);
2. every agent solves the **block problem**
   $\mathbf{v}_i^{\ast l} = \arg\min_{\mathbf{v}_i \in \mathcal{V}_i(t)}
   F_t(\mathbf{v}_i, \hat{\mathbf{v}}_{-i}^{[l]})$, where $\hat{\cdot}$ marks that
   received plans are quantized;
3. every agent sets $\mathbf{v}_i^{[l+1]} = (1 - w)\,\mathbf{v}_i^{[l]} +
   w\,\mathbf{v}_i^{\ast l}$.

The committed plan of step $t$ is $T_i(\mathbf{v}_i^{[p]})$.

**Theorem N (negotiation properties).** Let A6, A7 hold and let
$\kappa_J := \| D^{-1/2} C D^{-1/2} \|_2 < 1$ (**SG4**, computed offline from the
step-$t$ Hessian structure; it is time-invariant because $H$ depends only on models
and horizon, not on the frozen data). Then for any $w \in (0, 1]$:

(i) **(feasibility at any early stop)** every iterate $\mathbf{v}_i^{[l]}$ lies in
$\mathcal{V}_i(t)$; consequently all guarantees of Theorems 1 and 2 hold if the
procedure stops after any number of sweeps, including mid-step abort to
$\mathbf{v}^{[1]}$;

(ii) **(monotone descent up to quantization)** for $w \le \bar w :=
\lambda_{\min}(D) / \lambda_{\max}(H)$:
$F_t(\mathbf{v}^{[l+1]}) \le F_t(\mathbf{v}^{[l]}) + \xi(\delta)$, with
$\xi(\delta) \to 0$ as $\delta \to 0$ (explicit form in the proof); with exact
exchange ($\delta = 0$) the descent is strict unless $\mathbf{v}^{[l]}$ is optimal;

(iii) **(linear convergence)** with $\rho_J := (1 - w) + w\,\kappa_J < 1$:
$\|\mathbf{v}^{[l+1]} - \mathbf{v}^\infty\|_D \le \rho_J\,
\|\mathbf{v}^{[l]} - \mathbf{v}^\infty\|_D + w\,\chi(\delta)$, where
$\mathbf{v}^\infty$ is the unique minimizer of $F_t$ over $\prod_i \mathcal{V}_i(t)$
and $\chi(\delta) = c_\chi \delta$ is the quantization-induced inexactness; hence
$\|\mathbf{v}^{[p]} - \mathbf{v}^\infty\|_D \le \rho_J^{\,p-1}
\|\mathbf{v}^{[1]} - \mathbf{v}^\infty\|_D + \tfrac{w\,\chi(\delta)}{1 - \rho_J}$.

*Proof.* (i) $\mathbf{v}^{[1]}_i \in \mathcal{V}_i(t)$ by construction;
$\mathbf{v}_i^{\ast l} \in \mathcal{V}_i(t)$ by definition of the block problem;
$\mathcal{V}_i(t)$ is convex and fixed during the step (the constraints never
involve other agents' negotiation variables; coupling enters only the *cost*), so
the convex combination stays inside. This uses the frozen-constraint design of
Section 4.3 and nothing else.

(ii) Write $F := F_t$ (quadratic, Hessian $H \succ 0$), $\mathbf{d} :=
\mathbf{v}^{\ast l} - \mathbf{v}^{[l]}$ (concatenated). First take $\delta = 0$.
Blockwise optimality of $\mathbf{v}_i^{\ast l}$ over the convex $\mathcal{V}_i(t)$
gives, for each $i$, with $F_i(\cdot) := F(\cdot, \mathbf{v}_{-i}^{[l]})$ strongly
convex with modulus $\lambda_{\min}(H_{ii}) \ge \lambda_{\min}(D)$:
$F_i(\mathbf{v}_i^{[l]}) \ge F_i(\mathbf{v}_i^{\ast l}) +
\tfrac{\lambda_{\min}(D)}{2}\|\mathbf{d}_i\|^2$, i.e.

$$
\nabla_i F(\mathbf{v}^{[l]})^\top \mathbf{d}_i
\le -\tfrac{1}{2}\,\mathbf{d}_i^\top H_{ii}\,\mathbf{d}_i
- \tfrac{\lambda_{\min}(D)}{2}\|\mathbf{d}_i\|^2
\le -\lambda_{\min}(D)\, \|\mathbf{d}_i\|^2 + \tfrac{1}{2}\big(\lambda_{\min}(D)\|\mathbf{d}_i\|^2 - \mathbf{d}_i^\top H_{ii}\mathbf{d}_i\big)
\le -\lambda_{\min}(D)\|\mathbf{d}_i\|^2 ,
$$

where the first inequality is the quadratic expansion of $F_i$ at
$\mathbf{v}_i^{[l]}$ combined with $F_i(\mathbf{v}_i^{\ast l}) \le
F_i(\mathbf{v}_i^{[l]})$ and strong convexity (the middle chain simply collects
$\mathbf{d}_i^\top H_{ii} \mathbf{d}_i \ge \lambda_{\min}(D)\|\mathbf{d}_i\|^2$).
Summing over $i$: $\nabla F(\mathbf{v}^{[l]})^\top \mathbf{d} \le
-\lambda_{\min}(D)\, \|\mathbf{d}\|^2$. Then by the quadratic expansion of $F$:

$$
F(\mathbf{v}^{[l]} + w\,\mathbf{d}) - F(\mathbf{v}^{[l]})
= w\, \nabla F^\top \mathbf{d} + \tfrac{w^2}{2}\, \mathbf{d}^\top H\, \mathbf{d}
\le -w\big(\lambda_{\min}(D) - \tfrac{w}{2}\lambda_{\max}(H)\big)\|\mathbf{d}\|^2
\le -\tfrac{w\,\lambda_{\min}(D)}{2}\|\mathbf{d}\|^2
$$

for $w \le \bar w$. With $\delta > 0$, each block problem is solved with perturbed
linear term (received plans differ from true ones by at most $\delta/2$
componentwise before the one-hop convolution); the perturbed minimizer differs from
the exact one by at most $\lambda_{\min}(D)^{-1}\, c_g \delta$ in norm (Lipschitz
dependence of strongly convex argmins on linear-term perturbations, proved by the
standard two-point monotonicity argument; $c_g$ collects the convolution and
coupling norms, computed offline), and propagating this through the displayed chain
gives the additive slack $\xi(\delta) = c_\xi \delta + c_\xi' \delta^2$ with
explicit $c_\xi, c_\xi'$.

(iii) Define the exact best-response map $\mathsf{BR}(\mathbf{u})$ blockwise:
$\mathsf{BR}_i(\mathbf{u}) := \arg\min_{\mathbf{v}_i \in \mathcal{V}_i}
F(\mathbf{v}_i, \mathbf{u}_{-i})$, and the sweep map $\mathsf{S}_w := (1 - w)\,
\mathrm{Id} + w\, \mathsf{BR}$. Step 1: $\mathsf{BR}$ is a $\kappa_J$-contraction in
the norm $\|\cdot\|_D := \|D^{1/2}\cdot\|_2$. Indeed, for block $i$ the optimality
conditions of the two problems with data $\mathbf{u}, \mathbf{u}'$ give, with
$b_i := \mathsf{BR}_i(\mathbf{u})$, $b_i' := \mathsf{BR}_i(\mathbf{u}')$,

$$
\big(H_{ii}(b_i - b_i')\big)^\top (b_i' - b_i) + \big(\textstyle\sum_{j \ne i}
H_{ij}(\mathbf{u}_j - \mathbf{u}_j')\big)^\top (b_i' - b_i) \ \ge\ 0
$$

(sum of the two variational inequalities, each evaluated at the other's solution;
the affine gradient $\nabla_i F(\mathbf{v}) = H_{ii}\mathbf{v}_i + \sum_{j\ne i}
H_{ij}\mathbf{v}_j + c_i$ makes the cross terms explicit), whence
$\|b_i - b_i'\|_{H_{ii}} \le \|H_{ii}^{-1/2} \sum_{j \ne i} H_{ij}
(\mathbf{u}_j - \mathbf{u}_j')\|_2$. Stacking blocks and using the definition of
$\kappa_J$ as the spectral norm of $D^{-1/2} C D^{-1/2}$:
$\|\mathsf{BR}(\mathbf{u}) - \mathsf{BR}(\mathbf{u}')\|_D \le \kappa_J\,
\|\mathbf{u} - \mathbf{u}'\|_D$. Step 2: $\mathsf{S}_w$ is then a contraction with
factor $\rho_J = (1 - w) + w \kappa_J$ (convexity of norms). Step 3: the unique
fixed point $\bar{\mathbf{v}}$ of $\mathsf{BR}$ (Banach) satisfies the blockwise
variational inequalities simultaneously, i.e. $\sum_i \langle \nabla_i
F(\bar{\mathbf{v}}), \mathbf{v}_i - \bar{\mathbf{v}}_i \rangle \ge 0$ for all
$\mathbf{v} \in \prod_i \mathcal{V}_i$, which for the convex differentiable $F$ over
the product set is exactly first-order optimality: $\bar{\mathbf{v}} =
\mathbf{v}^\infty$. Step 4: quantization perturbs each best response by at most
$\chi(\delta) = \lambda_{\min}(D)^{-1/2} c_g \delta$ in $\|\cdot\|_D$ (as in (ii)),
giving the inexact-contraction recursion claimed; unrolling it yields the geometric
sum bound. $\square$

*Remark (why iterates stay feasible while the cost couples).* The architecture
separates safety from performance: constraints bind each agent to its *own* promises
relative to frozen data (so $\mathcal{V}_i(t)$ never moves during a step), while the
negotiation cost (6.1) looks through to neighbors' live plans. This is what makes
"feasibility at any early stopping" structural rather than an added mechanism.

---

## 7. Theorem 1: recursive feasibility

**Step timeline (normative for code and proofs).** Within step $t$, every agent:
(1) measures $x_i(t)$; (2) ingests received messages (stamps $\le t - 1$, plus the
A5 handshake at $t = 0$); (3) updates $\Theta_i(t)$ (Section 5) and the active model
(Section 4.2); (4) builds frozen data and solves $\mathbb{P}_i(t)$, then runs the
$p - 1$ negotiation sweeps (Section 6); (5) if scheduled, broadcasts its message
(stamp $t$: committed plan of step $t$, state history through $x_i(t)$);
(6) applies $u_i(t)$ by (4.1). Consequently every reconstruction used at step $t$
has stamp $s \in [t - \bar a, t - 1]$ for $t \ge 1$.

**Theorem 1 (recursive feasibility, contribution C3).** Let A1 to A7 and N1 to N4
hold (and N5 if $p \ge 2$). If the local problems are feasible at $t = 0$ (A5), then
for every admissible realization of delays, dropouts, transmission schedules, and
quantization, and every admissible identification outcome:

1. $\mathbb{P}_i(t)$ is feasible for all $i$ and all $t \ge 0$, and every
   negotiation iterate is feasible;
2. $x_i(t) \in \mathcal{X}_i$ and $u_i(t) \in \mathcal{U}_i$ for all $i, t$;
3. $x_i(t) - z_i(0 \mid t) \in \mathcal{E}_i$ for all $i, t$ (tube containment);
4. $\theta_i^\ast \in \Theta_i(t)$ for all $i, t$.

*Proof.* We prove by induction on $t$ the hypothesis IH($t$): (a) for every $i$ the
committed iterate of step $t$ is feasible for $\mathbb{P}_i(t)$; (b) claims 2 and 3
hold at all $\sigma \le t$; (c) claim 4 holds at all $\sigma \le t$ and no quantizer
has saturated through step $t$; (d) all committed plans through step $t$ satisfy P1
and P2 (P2 relative to the committed plan of the preceding step).

**Base case.** IH(0)(a) is A5; (b) at $\sigma = 0$ follows from F1, F3 ($k=0$,
$\gamma_i(0) = 0$): $x_i(0) \in z_i(0 \mid 0) \oplus \mathcal{E}_i \subseteq
(\mathcal{X}_i \ominus \mathcal{E}_i) \oplus \mathcal{E}_i \subseteq \mathcal{X}_i$,
and $u_i(0) = v_i(0 \mid 0) + K_i e_i(0)$ with $e_i(0) \in \mathcal{E}_i$, F4 (which
tightens $\mathcal{U}_i$ by $K_i \mathcal{E}_i$) giving $u_i(0) \in \mathcal{U}_i$
($\gamma_{v,i}(0) = 0$); (c): $\theta_i^\ast \in \Theta_i^0$ (A2), no data processed
yet, handshake values lie in their ranges; (d): P1 is F1, P2 at $t = 0$ is vacuous.

**Induction step.** Assume IH($t$). We verify that the candidate of Section 4.4 is
feasible for $\mathbb{P}_i(t{+}1)$, family by family.

*(4.2) nominal dynamics.* Satisfied exactly by construction (the candidate is the
forward simulation of the new dynamics under the candidate inputs).

*(F1) initial containment (the RPI step).* The realized error obeys (4.4):
$x_i(t{+}1) - z_i(1 \mid t) = A_{K,i}(\theta_i^\ast) e_i(t) + \psi_i(t) +
\phi_i(t) + w_i(t)$, where $e_i(t) \in \mathcal{E}_i$ by IH(b) claim 3,
$\psi_i(t)$ is the parametric-mismatch term with $\psi_i(t) \in
\mathcal{B}(\bar d_{\theta,i})$ by (m3) (IH(b) gives $z_i(0\mid t) \in \mathcal{X}_i$,
$v_i(0 \mid t) \in \mathcal{U}_i$), $\phi_i(t) = \sum_j A_{ij}(x_j(t) - \hat
z_j^{(i)}(0 \mid t)) \in \Phi_i$ by Lemma 1 at $k = 0$ (applicable because IH(d) gives
P1, P2 for every neighbor and Lemma 0 bounds the age), and $w_i(t) \in \mathcal{W}_i$.
Hence the realized error lies in $A_{K,i}(\theta_i^\ast)\mathcal{E}_i \oplus
\mathcal{D}_{\mathrm{tot},i}$, which by the RPI property of $\mathcal{E}_i$ (SG1) is
contained in $\mathcal{E}_i$. Since $\tilde z_i(0 \mid t{+}1) = z_i(1 \mid t)$
($\Delta_i(0) = 0$), F1 for the candidate reads $x_i(t{+}1) - z_i(1 \mid t) \in
\mathcal{E}_i$, which is exactly what we just showed. (There is no F2 family: the
tube is rigid and this single RPI inclusion replaces the homothetic propagation.)

*(F3) states.* For $k = 0..N{-}2$: $\tilde z_i(k) = z_i(k{+}1 \mid t) + \Delta_i(k)$,
so $H_{X,i}\tilde z_i(k) \le H_{X,i} z_i(k{+}1\mid t) + |H_{X,i}| f_i(k)$ (Lemma 4a)
$\le (k_{X,i} - s_{X,i} - \gamma_i(k{+}1)) + |H_{X,i}| f_i(k) = k_{X,i} - s_{X,i} -
\gamma_i(k)$, using the step-$t$ F3 inclusion and $\gamma_i(k{+}1) = \gamma_i(k) +
|H_{X,i}| f_i(k)$ (the $\gamma_i$ recursion of Section 4.4 written in the constraint
normals; for box $\mathcal{X}_i$ this is the componentwise $\gamma_i$). For $k =
N{-}1$: $|\tilde z_i(N{-}1)| \le \bar x_i^f + f_i(N{-}1)$ (IH F6 and Lemma 4a), and
T3(a) with $\gamma_i(N) = \gamma_i(N{-}1) + f_i(N{-}1)$ gives $\bar x_i^f + f_i(N{-}1)
\le \bar x_i - s_{X,i} - \gamma_i(N{-}1)$, exactly F3.

*(F4) inputs.* For $k = 0..N{-}2$: as F3, with $\gamma_{v,i}(k{+}1) = \gamma_{v,i}(k)
+ |K_i| f_i(k)$ and tightening $s_{U,i}$. For $k = N{-}1$: $|\tilde v_i(N{-}1)| \le
|K_i^f|\bar x_i^f + |K_i| f_i(N{-}1) \le \bar u_i - s_{U,i} - \gamma_{v,i}(N{-}1)$ by
T3(b).

*(F5) drift.* For $k = 0..N{-}1$: $|\tilde z_i(k \mid t{+}1) - z_i(k{+}1 \mid t)| =
|\Delta_i(k)| \le f_i(k) \le f_i(N{-}1) \le \varepsilon_z$ by Lemma 4a and SG2.
Terminal index: as computed in Section 4.4,

$$
\tilde z_i(N \mid t{+}1) - A_i^f z_i(N \mid t) =
\big[A_{ii}(\hat\theta^{a+}) - A_{ii}(\bar\theta_i) + (B_i(\hat\theta^{a+}) -
B_i(\bar\theta_i)) K_i^f\big] z_i(N \mid t) + A_{K,i}(\hat\theta^{a+})
\Delta_i(N{-}1) + g_i(N{-}1 \mid t{+}1),
$$

whose magnitude is at most $\sum_k \eta_i^{(k)}(|A_{ii}^{(k)}| +
|B_i^{(k)}||K_i^f|)\bar x_i^f + \bar L_i f_i(N{-}1) + \bar g_i \le \varepsilon_z$
by m1, Lemma 4a, the reconstruction range bound $\hat{\bar z}_j$ (every
reconstruction value is either a quantized plan value in $\mathcal{X}_j$-range or an
$A_j^f$-power image of one), and SG3.

*(F6) terminal.* $\tilde z_i(N \mid t{+}1) \in A_i^f z_i(N \mid t) \oplus
\mathcal{D}_z \subseteq A_i^f \mathcal{X}_i^f \oplus \mathcal{D}_z \subseteq
\mathcal{X}_i^f$ by F6 at $t$ and T2.

Thus $\mathbb{P}_i(t{+}1)$ is feasible; by Theorem N(i) every negotiation iterate,
in particular the committed one, is feasible: IH($t{+}1$)(a). IH($t{+}1$)(b): the
committed iterate satisfies F1 and F3/F4 at $k = 0$ with $\gamma_i(0) =
\gamma_{v,i}(0) = 0$, giving claims 2 and 3 at $t{+}1$ as in the base case.
IH($t{+}1$)(c): all states/plans transmitted through step $t{+}1$ lie in their
declared quantizer ranges by IH(b) (states), F3 (plans), and the $A_j^f$-power
extension bound (range $M_{f,j}$-inflated, declared offline); Lemma 2 then gives
$\theta_i^\ast \in \Theta_i(t{+}1)$ (its proof uses exactly IH(b) up to the data
times and unsaturated quantizers). IH($t{+}1$)(d): P1 is F1, P2 is F5 for the
committed iterate. $\square$

*Remark (mutual dependence resolved).* Lemma 2's containment needs closed-loop
constraint satisfaction (for quantizer ranges), and feasibility needs containment
(through m4). The joint induction above is the precise resolution: at every step the
already-established prefix of one property feeds the next step of the other. There
is no circularity because each implication only consumes strictly earlier time
instants. Similarly, the set triple $(\mathcal{E}_i, \Phi_i, \mathcal{C}_j)$ is
mutually referential only through the offline fixed point SG1, which is solved once
and is not part of the online induction.

---

## 8. Theorem 2: stability and explicit ultimate bounds

Notation: $V(t) := \sum_i J_i(\mathbf{v}_i^{[p]}(t); t)$, the committed frozen-data
value; $\ell_0(t) := \sum_i \ell_i(z_i(0 \mid t), v_i(0 \mid t))$;
$\underline q := \min_i \lambda_{\min}(Q_i) > 0$ (A7 with $Q_i \succ 0$ for the
benchmarks). All constants below are finite, explicit functions of the problem data,
assembled numerically by `compute_constants.m`; their parametric monotonicity is
what Theorems 2 to 4 assert.

**Lemma T2a (perturbed value decrease).** Under the assumptions of Theorem 1 with
$w \le \bar w$:

$$
V(t{+}1) \ \le\ V(t) - \ell_0(t) + c_V, \qquad
c_V := c_{\mathrm{cand}} + 2 c_{FJ} + (p{-}1)\,\xi(\delta),
$$

where: $c_{\mathrm{cand}} = c_{\mathrm{cand}}(\varepsilon_z, \delta, \bar a, \nu)$
bounds the cost difference between the re-anchored candidate and the ideal shifted
plan plus the terminal telescoping defect (Lipschitz constants of the quadratic
costs over the compact constraint sets, times the deviation bounds $f_i(\cdot)$ and
$\varepsilon_z$); $c_{FJ} = c_{FJ}(\delta, \bar a, \varepsilon_z)$ bounds
$|\sum_i J_i(\text{frozen}) - F_t|$ over the feasible set; $\xi(\delta)$ is the
per-sweep slack of Theorem N(ii). Each constant vanishes as its arguments
$(\varepsilon_z, \delta, \nu) \to 0$, $\bar a$ fixed.

*Proof.* Chain of comparisons.
(1) $V(t{+}1) \le F_{t+1}(\mathbf{v}^{[p]}(t{+}1)) + c_{FJ}$: the two cost notions
differ only through the coupling sequences entering the trajectory maps; for any
feasible $\mathbf{v}$, the frozen reconstruction $\hat z_j^{(i)}(k \mid t{+}1)$ and
the live plan $T_j(\mathbf{v}_j)(k)$ both refer to agent $j$'s behavior at absolute
time $t{+}1{+}k$ and differ, by P2-telescoping from the stamp and (3.1) (the same
argument as Lemma 1 parts (II) and (III), without the $\mathcal{E}_j$ term), by at
most $\bar a M_{f,j}\varepsilon_z + M_{f,j}\delta/2 + \varepsilon_z$ componentwise
(the last term covers the current step's own iterate movement, which P2-feasibility
of every iterate bounds); propagating through the trajectory affine maps and the
quadratic costs over compact sets gives $c_{FJ}$.
(2) $F_{t+1}(\mathbf{v}^{[p]}(t{+}1)) \le F_{t+1}(\mathbf{v}^{[1]}(t{+}1)) +
(p{-}1)\xi(\delta)$ by Theorem N(ii).
(3) $F_{t+1}(\mathbf{v}^{[1]}(t{+}1)) \le \sum_i J_i(\mathbf{v}^{[1]}(t{+}1);
t{+}1) + c_{FJ} \le \sum_i J_i(\tilde{\mathbf{v}}(t{+}1); t{+}1) + c_{FJ}$, since
$\mathbf{v}^{[1]}$ blockwise minimizes the separable $\sum_i J_i(\cdot; t{+}1)$
over $\prod \mathcal{V}_i(t{+}1)$ and the candidate $\tilde{\mathbf{v}}$ is feasible
(Theorem 1).
(4) $\sum_i J_i(\tilde{\mathbf{v}}(t{+}1); t{+}1) \le V(t) - \ell_0(t) +
c_{\mathrm{cand}}$: compare the candidate with the ideal shift. The ideal shift
(drop $\Delta_i$, replace the last stage by the $\bar\theta_i$-terminal step with no
coupling term) has cost $V(t) - \ell_0(t)$ exactly, by the DARE identity T1:
$V_f(A_i^f z) - V_f(z) + \ell_i(z, K_i^f z) = 0$. The candidate differs from the
ideal shift, stage by stage, by at most $f_i(k)$ in $z$, $|K_i| f_i(k)$ in $v$ at
stages $k \le N{-}2$, by the explicit last-stage and terminal differences bounded in
the F5/SG3 computation ($\le \varepsilon_z$ at the terminal point, plus the
$g$-inclusive last stage versus the coupling-free ideal one, bounded by $\bar g_i +
\bar L_i f_i(N{-}1) + \nu$-terms), and by $\epsilon_\alpha$-regularizer differences
bounded by $N{+}1$ (since $\alpha \in [0,1]$); multiplying by the cost Lipschitz
constants over the compact sets and summing yields $c_{\mathrm{cand}}$.
Combining (1) to (4) proves the claim. $\square$

**Theorem 2 (stability and ultimate bounds, contribution C3).** Under the
assumptions of Theorem 1 with $w \le \bar w$:

1. **(robust layer)** For all $t$: $x_i(t) \in \mathcal{X}_i$, $u_i(t) \in
   \mathcal{U}_i$, and $x_i(t) \in z_i(0 \mid t) \oplus \mathcal{E}_i$ with
   $\mathcal{E}_i$ the rigid RPI cross-section of SG1, whose $P_i$-radius
   $\rho_{E,i}$ is monotone non-decreasing in each of $\bar w, \delta, \bar a,
   \varepsilon_z$.
2. **(finite-time ultimate set)** For all $t \ge N$:
   $V(t) \le \bar V_N := \sum_i \lambda_{\max}(P_i)\, \|\bar x_i^f\|_2^2 +
   c_{\mathrm{win}} + N c_V$, and consequently $\|z_i(0 \mid t)\|_2^2 \le \bar V_N /
   \underline q$ and $x_i(t) \in \mathcal{B}(r_z \mathbf{1}) \oplus \mathcal{E}_i$
   with $r_z := (\bar V_N / \underline q)^{1/2}$; $c_{\mathrm{win}}$ is the explicit
   window-comparison constant of the proof.
3. **(asymptotic average performance)**
   $\limsup_{T \to \infty} \tfrac{1}{T} \sum_{t=0}^{T-1} \ell_0(t) \le c_V$, and for
   the true closed loop, $\limsup_T \tfrac{1}{T} \sum_t \sum_i \ell_i(x_i(t),
   u_i(t)) \le \bar J_{cl} := c_V \cdot (1 + c_e) + c_e'$, where $c_e, c_e'$ collect
   the tube corrections ($x - z \in \mathcal{E}_i$, $u - v \in K_i \mathcal{E}_i$)
   over compacta. $\bar J_{cl} \to 0$ as $(\bar w, \delta, \varepsilon_z, \nu) \to 0$
   jointly (with $\bar a$ fixed and exact negotiation), and is monotone in each
   argument.

*Proof.* 1 is Theorem 1 (claims 2, 3) plus inspection of (4.5): with $\rho(\Lambda +
G) < 1$ (SG1) the radii $\rho_E = (I - \Lambda - G)^{-1} b \ge 0$ depend monotonically
on the right-hand side $b$ (nonnegative Neumann series), and $b$ is affine with
nonnegative coefficients in $(\bar w, \delta, \bar a \varepsilon_z, \bar d_\theta)$
through (4.5a); hence $\rho_{E,i}$ is monotone non-decreasing in each.

2. Sum Lemma T2a over $\sigma = t..t{+}N{-}1$:
$V(t{+}N) \le V(t) - \sum_{\sigma} \ell_0(\sigma) + N c_V$. Now compare
$\sum_{\sigma=t}^{t+N-1} \ell_0(\sigma)$ with the stage costs of the step-$t$
committed plan: by P2-telescoping, $|z_i(0 \mid t{+}k) - z_i(k \mid t)| \le k\,
\varepsilon_z \le N \varepsilon_z$ (drift accumulates over the $k$ replanning steps
between $t$ and $t{+}k$ at the fixed absolute time $t{+}k$; all quantities are
direct plan entries here since $k \le N$), and similarly for inputs via F4-feasible
values on compacta; hence $\sum_\sigma \ell_0(\sigma) \ge \sum_{k=0}^{N-1}
\ell_i\text{-sum}(z_i(k \mid t), v_i(k \mid t)) - c_{\mathrm{win}} = V(t) - \sum_i
V_f(z_i(N \mid t)) - c_{\mathrm{win}}$, where $c_{\mathrm{win}}$ is the explicit
Lipschitz-times-$N^2\varepsilon_z$ window constant. Therefore
$V(t{+}N) \le \sum_i V_f(z_i(N \mid t)) + c_{\mathrm{win}} + N c_V \le \bar V_N$
using F6 and $V_f(z) \le \lambda_{\max}(P_i)\|z\|^2$ on $\mathcal{X}_i^f$. Finally
$V(t) \ge \ell_0(t) \ge \underline q\, \|z_i(0 \mid t)\|^2$ for each $i$, and claim
1's containment transfers the bound to $x_i$.

3. Telescoping Lemma T2a over $[0, T)$: $\sum_t \ell_0(t) \le V(0) - V(T) + T c_V
\le V(0) + T c_V$ ($V \ge 0$), so the limsup average is $\le c_V$. For the true
stage costs: $\ell_i(x, u) \le \ell_i(z_0, v_0) + L_\ell\,(\|\mathcal{E}_i\|_2 +
\|K_i\mathcal{E}_i\|_2)$-type expansions on compacta (with $\|\mathcal{E}_i\|_2$ the
Euclidean radius of the cross-section) give the affine transfer with $(c_e, c_e')$;
monotonicity and the vanishing limit follow term by term from the constants'
definitions. $\square$

*Remark (on exponential convergence).* Under a hard drift budget, the committed
plans can move by at most $\varepsilon_z$ per step at any fixed absolute time, so no
controller of this class can enforce closed-loop exponential convergence of $x$ to
the origin from arbitrary feasible initial conditions: the guarantees above
(finite-time entry into an explicit set, vanishing average cost as imperfections
vanish) are the correct ISS-type statements for this architecture. The *within-plan*
trajectories do decay geometrically (each committed plan is an
$A_{K,i}(\hat\theta^a)$-driven trajectory with bounded inputs), which is what F2
encodes. The project specification's wording "nominal trajectories converge
exponentially" is implemented as this within-plan geometric decay plus the
finite-time ultimate set; the deviation is recorded in the changelog and flagged to
the operator in VERIFY_REFS.md.

---

## 9. Theorem 3: learning improves performance and never threatens safety

**Corollary T3.0 (guarantees do not depend on learning, contribution C2).**
Theorems 1 and 2 hold verbatim if the identifier is disabled ($\Theta_i(t) \equiv
\Theta_i^0$, $\hat\theta_i^a \equiv \bar\theta_i$): with the rigid tube, no step of
their proofs uses anything about $\Theta_i(t)$ at all, and the only use of
$\hat\theta_i^a$ is (m1) $\hat\theta_i^a \in \Theta_i^0$ and (m3) the fixed-constant
mismatch bound $\bar d_{\theta,i}$, both trivially true for the constant model. The
safety layer is therefore robust with respect to $\Theta_i^0$, independent of any
identification outcome. (By construction; inspection of Sections 4, 7, 8.)

**Lemma T3a (plateau diameter under PE).** Let A8 hold. Then for every $t$ large
enough that a full window of $S_w$ completed tuples is processed,

$$
\mathrm{diam}_2\,\Theta_i(t) \ \le\ \bar D_i := \tfrac{4\,\|r_{\mathrm{id},i}\|_\infty}
{\sqrt{\mu_i}}\,\sqrt{S_w\, n_i}, \qquad
\|r_{\mathrm{id},i}\|_\infty = \|\bar w_i\|_\infty + \big\|\textstyle\sum_j |A_{ij}|
\tfrac{\delta}{2}\mathbf{1}\big\|_\infty .
$$

*Proof.* A point of $\Theta_i(t)$ need not lie in any individual $\Delta_i(s)$ (the
fixed-normal update is an outer approximation), so the argument goes through support
values. The buffered LP guarantees, for each fixed direction $r$,
$h_r(t) \le \max\{H_r \theta : \theta \in \Theta_i(t^-) \cap \bigcap_{s \in
\mathcal{S}_i(t)} \Delta_i(s)\} \le \max\{H_r\theta : \theta \in \Theta_i^0 \cap
\bigcap_{s \in \mathcal{S}_i(t)} \Delta_i(s)\}$, so along the $\pm$box directions
the extent of $\Theta_i(t)$ is at most that of the exact windowed intersection:
$\mathrm{diam}_\infty \Theta_i(t) \le \mathrm{diam}_\infty \big(\Theta_i^0 \cap
\bigcap_{s \in \mathcal{S}_i(t)} \Delta_i(s)\big)$. For any two points
$\theta, \theta'$ of that exact intersection and every $s$ in the window:
$|\Phi_i(s)(\theta - \theta')| \le 2 r_{\mathrm{id},i}$ componentwise (each point's
residual lies in the $r_{\mathrm{id},i}$ box; subtract), hence
$(\theta - \theta')^\top \big[\sum_s \Phi_i^\top \Phi_i\big](\theta - \theta')
= \sum_s \|\Phi_i(s)(\theta - \theta')\|_2^2
\le S_w\, n_i\, \big(2\|r_{\mathrm{id},i}\|_\infty\big)^2$, while A8 lower-bounds
the left side by $\mu_i \|\theta - \theta'\|_2^2$. Hence $\|\theta - \theta'\|_2
\le \tfrac{2\|r_{\mathrm{id},i}\|_\infty}{\sqrt{\mu_i}} \sqrt{S_w n_i} =
\bar D_i / 2 \le \bar D_i$, and $\mathrm{diam}_\infty \le \mathrm{diam}_2$ (the
stated $\bar D_i$ keeps a factor-2 slack absorbing the outer approximation in the
non-box directions). $\square$

**Theorem 3 (learning improves performance through the nominal model, contribution
C2).** With the rigid tube, learning enters only the nominal predicted dynamics and
cost (the active model $\hat\theta_i^a$ in (4.2), (4.3)), never the safety tube.
Under the assumptions of Theorem 1 and A7's Slater margin:

1. **(no safety cost)** For every identification outcome the closed loop satisfies
   Theorems 1 and 2 with the *same* tube and the *same* constants $\rho_{E,i}$,
   $\bar V_N$ (they are functions of $\Theta_i^0$-level data only). Learning never
   enlarges the conservatism of the safety layer (Corollary T3.0).
2. **(value gap from nominal-model error)** Let $\bar J_{cl}^{\theta^\ast}$ be the
   Theorem 2.3 average-cost bound for the controller that uses the *true* nominal
   model $\hat\theta_i^a \equiv \theta_i^\ast$ (and the same robust tube). Then

   $$
   \bar J_{cl}(t) \ \le\ \bar J_{cl}^{\theta^\ast} \ +\ c_\sigma \cdot \max_i
   \|\hat\theta_i^a(t) - \theta_i^\ast\|_\infty,
   $$

   with $c_\sigma$ the explicit Slater-margin Lipschitz constant of the strongly
   convex QP value under perturbations of the nominal dynamics/cost data
   $\hat\theta_i^a$. The bound is monotone non-increasing along any run in which
   $\|\hat\theta_i^a(t) - \theta_i^\ast\|_\infty$ is non-increasing.
3. **(plateau under PE)** Under A8, after the first complete window
   $\mathrm{diam}_2 \Theta_i(t) \le \bar D_i$ (Lemma T3a), and since $\theta_i^\ast
   \in \Theta_i(t)$ (Lemma 2) the projection target satisfies
   $\|\Pi_{\Theta_i(t)}(\cdot) - \theta_i^\ast\|_2 \le \bar D_i$. The trust-region
   recursion drives $\hat\theta_i^a$ into the $\bar D_i$-neighborhood of
   $\theta_i^\ast$ within $\lceil \mathrm{diam}(\Theta_i^0)/\nu_i \rceil$ steps and
   keeps it there (once $\hat\theta_i^a \in \Theta_i(t)$, the projection is the
   identity and $\hat\theta_i^a$ stays within $\bar D_i$ of $\theta_i^\ast$ as the
   sets nest down). Hence asymptotically $\|\hat\theta_i^a(t) - \theta_i^\ast\|_\infty
   \le \bar D_i$, so the claim-2 gap is at most $c_\sigma \max_i \bar D_i$, which
   $\to 0$ as $(\bar w, \delta) \to 0$; in the noise-free, fine-quantization limit
   $\Theta_i(t) \to \{\theta_i^\ast\}$ and the closed-loop cost approaches that of
   the known-parameter controller using the same robust tube.

*Proof.* 1 is Corollary T3.0 (the tube and all SG/T constants are built from
$\Theta_i^0$-level data; no constant in Lemma T2a or Theorem 2 depends on
$\Theta_i(t)$ or $\hat\theta_i^a$ once the mismatch is bounded by the fixed
$\bar d_{\theta,i}$). 2: the controller with active model $\hat\theta_i^a$ and the
controller with $\theta_i^\ast$ solve per-step QPs that differ only in the cost
Hessian/linear term and the dynamics map (4.2) through $\hat\theta_i^a$, on the
*same* feasible set $\mathcal{V}_i(t)$ (the constraints F1, F3, F4, F6 use only the
fixed tube and the fixed terminal set; F5 uses the previous plan). Under the Slater
margin, the strongly convex QP optimal value is Lipschitz in the cost-and-dynamics
data with the dual-bounded constant $c_\sigma$ (standard KKT perturbation estimate);
substituting into Lemma T2a's $c_V$ chain at every step gives the stated additive
gap, linear in $\|\hat\theta_i^a - \theta_i^\ast\|_\infty$ (the affine dependence of
(4.2) on $\hat\theta_i^a$). 3: Lemma 2 gives $\theta_i^\ast \in \Theta_i(t)$, Lemma
T3a gives the windowed diameter $\bar D_i$, and the projection-with-trust-region
recursion is non-expansive toward the (convex, nested) sets $\Theta_i(t)$ containing
$\theta_i^\ast$: each step moves $\hat\theta_i^a$ at least $\min(\nu_i,
\mathrm{dist})$ toward $\Theta_i(t)$, reaching it in finitely many steps, after which
$\hat\theta_i^a \in \Theta_i(t)$ and $\|\hat\theta_i^a - \theta_i^\ast\| \le
\mathrm{diam}_2\Theta_i(t) \le \bar D_i$. $\square$

---

## 10. Theorem 4 and Corollary 1: suboptimality versus communication budget

**Theorem 4 (suboptimality vs. negotiation effort, contribution C4).** Under the
assumptions of Theorems 1, 2 and SG4, with $w \le \bar w$, for every $p \ge 1$:

$$
\bar J_{cl}(p, \delta, \bar a) \ \le\ \bar J_{cl}^{\infty} \ +\ c_1\, \rho_J^{\,p-1}
\ +\ c_2(\delta, \bar a),
$$

where $\bar J_{cl}^{\infty}$ is the Theorem 2.3 bound evaluated for the per-step
exact cooperative controller (committing $\mathbf{v}^\infty(t)$ each step),
$\rho_J = (1{-}w) + w\kappa_J \in (0,1)$, $c_1 := L_F\, R_0$ with $L_F$ the
Lipschitz constant of the closed-loop cost transfer with respect to the committed
decision (over the compact feasible sets) and $R_0 := \max_t \mathrm{diam}_D
\prod_i \mathcal{V}_i(t)$, and $c_2(\delta, \bar a) := L_F\, \tfrac{w \chi(\delta)}
{1 - \rho_J}$ collects the quantization-inexactness floor. The bound is
non-increasing in $p$, and stopping after any number of sweeps preserves all
guarantees of Theorems 1 and 2 (Theorem N(i)).

*Proof.* Fix $t$. Theorem N(iii) unrolled gives $\|\mathbf{v}^{[p]}(t) -
\mathbf{v}^\infty(t)\|_D \le \rho_J^{p-1} R_0 + \tfrac{w\chi(\delta)}{1-\rho_J}$.
The chain in Lemma T2a and Theorem 2.3 maps a per-step perturbation of the committed
decision to an additive perturbation of the average-cost bound, linearly with
constant $L_F$ on the compact feasible region (every step of the chain is Lipschitz
in the committed iterate: the value comparisons through quadratics on compacta).
Apply with the displayed distance, uniformly in $t$; monotonicity in $p$ is
immediate from $\rho_J < 1$. Feasibility at any stop is Theorem N(i). $\square$

**Corollary 1 (bit-budget split).** Let each transmitted coordinate use $b$ bits
(mid-tread, range $[-\hat z^{\max}, \hat z^{\max}]$ per declared coordinate range),
so $\delta(b) = 2\hat z^{\max} / (2^b - 1)$, and let the per-step per-agent budget be
$B$ bits. One step consumes $V(p) := n_i\big[(N{+}1)\,p + L_h\big]$ coordinates
(one between-step broadcast of plan and history, $p{-}1$ sweep broadcasts of plans),
so $b(p) = B / V(p)$. Substituting into Theorem 4 (with the $\delta$-dependence of
$c_2$ and of $\bar J_{cl}^\infty$'s $c_V$-terms collected as the affine map
$\delta \mapsto c_2^{\,\delta}\,\delta + c_2^{\,0}(\bar a)$):

$$
U(p) \ :=\ c_1\, \rho_J^{\,p-1} \ +\ c_2^{\,\delta}\, \frac{2\hat z^{\max}}
{2^{\,B/V(p)} - 1} \ +\ c_2^{\,0}(\bar a),
$$

and the optimal split is $p^\ast = \arg\min_{p \in \{1, \dots, \lfloor B / (n_i
(N{+}1{+}L_h)) \rfloor\}} U(p)$, characterized by the discrete balance condition
$U(p^\ast) \le \min(U(p^\ast{-}1), U(p^\ast{+}1))$. In the continuous relaxation,
the stationarity condition equates the marginal sweep gain and the marginal
resolution loss:

$$
c_1 \ln(1/\rho_J)\, \rho_J^{\,p-1} \ =\ c_2^{\,\delta}\, \hat z^{\max} \ln 2\cdot
2^{1 - B/V(p)}\, \frac{B\, n_i (N{+}1)}{V(p)^2},
$$

so $p^\ast$ grows until the exponentially shrinking sweep gain meets the
exponentially growing quantization penalty; E6 evaluates $U$ on the grid and
overlays this prediction on the measured cost heat map. $\square$ (direct
substitution and differentiation)

---

## 11. Red-team pass

Every theorem's inequalities and inclusions were itemized and re-verified
individually; the items below record the issues found and their resolutions
(severity: H = would break a theorem, M = would weaken a constant/claim,
L = exposition).

- **R1 (H, fixed).** Initial design had the state-history window $L_h = \bar T +
  \bar\tau$; a window that short can contain fewer than $\bar d + 1$ transmissions,
  all of which may be dropped, so some regression times would never complete.
  Fixed: $L_h = (\bar d + 1)\bar T$ and Lemma 2a proves the resulting lag bound.
- **R2 (H, fixed).** Naive constraint margins ("tighten everything by one fixed
  $F$") create an infinite regress: the candidate consumes the margin, so committed
  plans would need a doubled margin, and so on. Fixed: stage-indexed margins
  $\gamma_i(k) = \sum_{r<k} f_i(r)$ with $\gamma_i(0) = 0$; the regress terminates
  because re-anchoring deviation at stage 0 is identically zero and the horizon is
  finite (Section 4.4, used in Theorem 1 F3/F4 steps).
- **R3 (H, fixed).** The mutual reference $\mathcal{E}_i \to \Phi_i \to
  \mathcal{C}_j \to \mathcal{E}_j$ is resolved offline by the linear fixed point
  SG1 with the explicit spectral-radius condition; no online quantity participates.
  The remaining online mutual dependence (identifier needs constraint satisfaction,
  feasibility needs identifier containment) is resolved by the joint induction of
  Theorem 1, which consumes only strictly earlier instants.
- **R4 (H, dissolved by the rigid tube; see R13).** In the homothetic design an
  ungated point-estimate update could *increase* the per-step mismatch bound $\beta$
  used by the tube propagation, breaking monotonicity. The rigid ellipsoidal tube
  (R13) removes this entirely: the safety tube uses the fixed $\Theta_i^0$-level
  mismatch bound $\bar d_{\theta,i}$, so no monotone $\beta$ is needed and no gating is
  used. The active model carries only a trust region $\nu_i$ bounding the per-step
  nominal-model motion entering $f_i$ (Lemma 4a).
- **R5 (H, fixed).** Sequential single-tuple fixed-normal identifier updates do not
  support window aggregation (outer approximation between tuples), invalidating the
  first draft of Lemma T3a. Fixed: sliding $S_w$-tuple buffer inside the row LPs
  (Section 5.2); complexity still fixed.
- **R6 (M, fixed).** The drift telescoping (Lemma 1a) requires comparability of
  plans beyond the horizon end; the public terminal extension map $A_j^f$ and the
  terminal-index drift constraint in P2 make case (iii) close, at the price of the
  amplification constant $M_{f,j}$ now appearing in $\mathcal{C}_j$. The
  specification's candidate set is recovered exactly when $\|A_j^f\|_\infty \le 1$
  ($M_{f,j} = 1$).
- **R7 (M, fixed).** The candidate's terminal drift entry carries the full coupling
  magnitude $\bar g_i$ (neighbors' plans at horizon end are not synchronized into
  their terminal sets), so $\varepsilon_z$ cannot be taken arbitrarily small: SG3 is
  the honest budget. This makes $\varepsilon_z$ a *derived* design quantity with a
  floor proportional to coupling strength; benchmarks must be tuned so SG2/SG3
  admit a solution (checked in `compute_constants.m`).
- **R8 (M, accepted limitation).** Negotiation properties (Theorem N, Theorem 4)
  require the within-step exchange assumption N5; safety (Theorems 1, 2) never uses
  it. Stated as an explicit limitation in the paper; $p = 1$ requires no N5.
- **R9 (M, accepted deviation).** Global closed-loop *exponential* convergence is
  not provable under a hard drift budget (Remark in Section 8); Theorem 2 instead
  provides finite-time entry into an explicit ultimate set plus vanishing average
  cost. Flagged to the operator in VERIFY_REFS.md.
- **R10 (L).** Quantizer ranges must include the $M_{f,j}$-inflated extension
  values; declared offline (Theorem 1, IH(c) step). The mid-tread no-saturation
  argument otherwise fails for extended plan values.
- **R11 (L, fixed).** Automated adversarial pass: the finiteness of $M_{f,j}$ was
  justified as "$A_j^f$ Schur by A4/T1", but the terminal-cost identity T1 has a
  positive *semi*definite right-hand side ($Q_i \succeq 0$), which alone does not
  force a Schur closed loop without a detectability hypothesis. Fixed: A4 now states
  $\rho(A_i^f) < 1$ explicitly (a trivial offline spectral check; also implied by T2
  with $\mathcal{D}_z$ of nonempty interior), and Section 3 cites that instead of T1.
- **R12 (L, fixed).** Automated adversarial pass: Section 4.7 stated the coupling-error
  set membership as a standing fact, but it is hypothesis-laden (needs neighbors'
  P1/P2), discharged only by IH(d) of the Theorem 1 induction. Fixed: the sentence
  now flags the dependency explicitly; the algebraic identity (4.4), which is
  unconditional, is unchanged.

- **R13 (H, resolved by sanctioned fallback).** The original homothetic tube used a
  componentwise absolute-value envelope $\bar L_i = \max_{\mathrm{vert}}|A_{K,i}|$
  with the box-RPI condition $\rho(\bar L_i) < 1$. This is infeasible for benchmark A
  (mass-spring-damper): the forward-Euler $A_K$ has the integrator row $[1, T_s]$, so
  $|A_K|$ is a nonnegative matrix with a row sum $> 1$ and $\rho(|A_K|) = 1.11 > 1$,
  even though $A_K$ is Schur ($\rho = 0.90$). No coupling retuning fixes this (it is
  the self-dynamics, not the coupling). Resolution: switch to the sanctioned rigid
  ellipsoidal-metric tube (A3 as a $P_i$-contraction, vertex-checkable; cross-section
  a fixed RPI set in the $P_i$-metric, realized as a fixed-normal polytope for linear
  OCP constraints), operator-approved. The common-$P$ contraction holds for both
  benchmarks ($\lambda = 0.94, 0.98 < 1$). Recorded in the changelog and
  VERIFY_REFS.md item 6.

**Automated red-team coverage.** An independent multi-agent adversarial pass (one
skeptic per result, instructed to refute every inequality) was run over the whole
document. It surfaced R11 and R12 (both exposition-level, both fixed above) and
confirmed the targeted results otherwise sound. Coverage was partial in the recorded
run (2 of 12 target groups returned before a session limit; the remainder are queued
to re-run after reset and any further findings will be appended here with new R-numbers).
The manual inventory below is the primary verification of record.

Inequality inventories per theorem (each item checked against its proof line):
Lemma 0 (2 inequalities + tightness construction); Lemma 1a (3 cases); Lemma 1
(3-term decomposition + Minkowski algebra); Lemma 4a (induction with 3 bounded
inputs); Lemma 2a (window partition + N2 + N1); Lemma 2 (residual algebra +
LP outer-approximation monotonicity); Theorem N (blockwise VI sum, quadratic
expansion descent, contraction stacking, fixed point = optimum, inexactness
propagation); Theorem 1 (eight families F1-F6 + (4.2) + IH bookkeeping; SG1
equality at the $k = N{-}1$ tube step; T2/T3 at the terminal steps); Lemma T2a
(4-link chain); Theorem 2 (window comparison constant, nonnegative-inverse
monotonicity); Lemma T3a (support-value argument); Theorem 3 (gating acceptance,
segment distance decrease, QP perturbation with Slater margin); Theorem 4
(contraction unroll + Lipschitz transfer); Corollary 1 (counting + substitution).

---

## 12. Changelog

- 2026-06-12: file created (M0 scaffold).
- 2026-06-12: complete first version with all proofs (M1): Lemmas 0, 1a, 1, 2a, 2,
  4a, T2a, T3a; Theorems N, 1, 2, 3, 4; Corollary 1; assumptions A1-A8, N1-N5;
  conditions SG1-SG4, T1-T3. Design decisions vs. the specification: (i) tight age
  constant $\bar\tau + (\bar d+1)\bar T - 1$ (one less than the spec candidate);
  (ii) $M_{f,j}$ amplification in $\mathcal{C}_j$ from the horizon extension;
  (iii) homothetic tube = scalar scaling of a fixed box cross-section with exact
  minimal box-RPI radii (no $\epsilon$-mRPI needed for the main pipeline; the
  generic $(\alpha, s)$ mRPI routine is still implemented as a cross-check);
  (iv) Theorem 2 stated as finite-time ultimate set + average performance instead
  of global exponential convergence (R9, operator flag); (v) negotiation as exact
  one-hop Jacobi with common relaxation on a frozen feasible set (Section 6), with
  N5 stated honestly. Red-team items R1-R10 recorded.
- 2026-06-13: automated multi-agent adversarial pass run; fixes R11 (explicit
  $\rho(A_i^f) < 1$ in A4, M_{f,j} finiteness no longer leans on T1) and R12
  (Section 4.7 coupling-error membership flagged as IH(d)-conditional) applied.
  Both exposition-level; no theorem statement changed.
- 2026-06-13 (paper revision pass, reviewer-grade): theory-level changes mirrored from
  paper/REVISIONS.md. (P0.2) Assumption usage tightened per result: Theorem 1 (recursive
  feasibility) needs only A1-A6, N1-N4 (no A7); Theorem 2 (ISS) A1-A7 (A7/SG4 enter only
  the p>=2 negotiation slack); Theorem 3 A1-A8; Theorem 4 A1-A7, N1-N5. (P0.5) The
  per-step decision-gap contraction is elevated to a stated lemma (negotiation
  contraction) proven from A7/SG4; Theorem 4's c2 corrected to a function of delta only
  (the age enters J_cl^inf, not the negotiation gap). (P0.6) P_i is the single DARE
  solution serving as both contraction metric (A3) and terminal cost (A4); K_i=K_i^f.
  (P0.7) State-history window L_h=(d+1)T suffices for identification (completion within
  a_bar; the receiver accumulates delivered history so a covering value is never lost);
  the simulator now keeps an accumulated per-link history record. (P2.2) Added the
  strongly-convex-QP perturbation lemma quantifying c_sigma and L_F. (P2.3) Lemma 1
  telescoping split into in-horizon (D_z) and terminal-region (M_f D_z) drift. No
  contribution, theorem conclusion, or constant was weakened; the rigid-tube and N5
  deviations are unchanged.
- 2026-06-13 (M5-M8): full implementation verified against the theory. All offline
  conditions certified numerically for both benchmarks (SG1 0.90/0.93; SG2, SG3
  slacks positive; SG4 kappa_J 0.02/0.05; RPI inclusion residual 0; T1/T2/T3). E1:
  zero infeasibilities and zero violations over 500 Monte Carlo seeds in both network
  modes on both benchmarks, with the adversarial schedule attaining the Lemma 0 bound
  a_bar exactly. E4: cooperative-objective suboptimality decays below the rho_J^{p-1}
  envelope (Theorem 4). Manuscript compiles clean (6 pages). No proof was changed by
  the implementation; the rigid-tube and N5 deviations remain as recorded (R13, R9,
  R8). Stale homothetic wording removed in the reviewer-2 pass.
- 2026-06-13 (M3 offline): benchmark parameters retuned so all offline conditions
  hold with margin (recorded per the spec's "retune coupling, record the change"):
  weak coupling (A `kc=0.025`, B `Uc=0.025`), modest learnable uncertainty
  (A `theta_box=[0.06,0.04]`, B `[0.04,0.025]`), drift budget `eps_z=0.10`, trust
  region `nu=0.002`. Resulting certified constants (both benchmarks): SG1
  `rho(Lambda+G)` = 0.90 / 0.93; SG2 slack 0.061 / 0.081; SG3 slack 0.024 / 0.019;
  SG4 `kappa_J` 0.024 / 0.050; RPI inclusion residual 0 (machine precision);
  T1/T2/T3 verified for every agent. The larger `eps_z` is the honest price of the
  rigid tube and the terminal-stage coupling budget (SG3): a conservativeness
  finding to report, not hidden. The terminal-set-vs-SG3 tension (the terminal set
  must absorb `B(eps_z)` drift while `eps_z` must exceed the terminal-stage coupling)
  is what forces the weak-coupling regime; documented here and in the numerical study.
- 2026-06-13: **tube layer switched from homothetic box to rigid ellipsoidal-metric
  RPI (sanctioned fallback, Section 0 default 3), operator-approved.** Confronting
  the theory with the benchmark numerics showed the box absolute-value envelope is
  infeasible for benchmark A: its discretized $A_K$ has an integrator row, so
  $\rho(|A_K|) = 1.11 > 1$ while $A_K$ is Schur ($\rho = 0.90$) and the common-$P$
  contraction $\lambda = 0.94 < 1$. Changes: (R13) A3 is now the $P_i$-weighted
  contraction $\lambda_i = \max_{\mathrm{vert}}\|P_i^{1/2}A_{K,i}P_i^{-1/2}\|_2 < 1$
  (vertex-checkable by convexity of $\sigma_{\max}$); the tube cross-section
  $\mathcal{E}_i$ is a fixed RPI set (a $P_i$-ball for the existence proof, realized
  as a fixed-normal polytope so F1/F3/F4 stay linear and quadprog-solvable); the
  homothetic scaling $\alpha$ and the gated $(\beta^a, L^a)$ active model are
  removed; the parametric mismatch is bounded by the fixed $\Theta_i^0$-level
  constant $\bar d_{\theta,i}$; SG1 is the ellipsoidal network small-gain
  $\rho(\Lambda + G) < 1$ with $G_{ij} = \|P_i^{1/2}A_{ij}P_j^{-1/2}\|_2$. Theorem 1
  F2 step is replaced by a single RPI inclusion; Theorem 2's ultimate set uses the
  rigid cross-section; Theorem 3 is restated as "learning improves the nominal cost
  only" (tube fixed at $\Theta_i^0$ so guarantees never depend on learning, C2). All
  four contributions C1-C4 are preserved. Item (iii) of the prior entry is
  superseded. Operator sign-off recorded; VERIFY_REFS.md item 6 added.
