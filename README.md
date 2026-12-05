# Uncertainty Principles from Majorization and Entropy in the Binary Case

This repository holds the manuscript and the numerical code for the GTIIT
exploratory research project *Uncertainty principles from majorization and
entropy in the binary case* (tentative title in the GTIIT graduate application
form).

- **Paper authors:** Rui Zhu, Gilad Gour and Marcelo F. Ciappina, in that order
- **Supervisors:** Dr. Marcelo Ciappina and Dr. Gilad Gour
- **Deliverable:** a clear, thesis-level treatment of majorization and entropic
  uncertainty relations for two-outcome (binary) measurements, as set out in
  the research plan
- **Status:** close-to-final draft (October 2026). After Marcelo's latest
  comments the paper has a new abstract, defines POVMs in the introduction,
  explains the $81.3^\circ$ crossover with Maassen–Uffink in the Discussion, no
  longer refers to the code in the appendix, and has a data availability
  statement. The Discussion now also relates the results to quantum optics
  (minimum-uncertainty and squeezed states, single-photon polarization,
  detector efficiency mismatch, binary measurements on light modes), and
  Lemma 2 credits the earlier derivations of the ellipse. After an internal
  referee review of Secs. I–II, the introduction states the answer to its
  question and separates known from new results, Theorem 1's optimality is
  credited to Li–Qiao (2019), the Rényi-order dependence to Zozor–Bosyk–Portesi
  (2013), and Sec. II is more precise (parameter ranges, lattice conditions,
  Tsallis order renamed $\gamma$). After the review of Secs. III–IV, Theorems 1
  and 2 cite their sources in the header, Proposition 1 also covers the
  tensor-product bound (new subsection IV C), and Sec. III shows that every
  Rényi and Tsallis sum is minimized on the boundary of the ellipse. After the
  review of Sec. V, Corollaries 1–2 cite their sources, the mixed-order
  discussion and open question (iv) credit Xiao–Fang–Gour (2019), Fig. 4 no
  longer calls the $\alpha>1$ continuation "not a bound", and
  `verify_bounds.py` checks every number quoted in Sec. V C. After the review
  of Secs. VI–VII, the new Proposition 3 settles attainment for POVMs (never
  for non-commuting effects; with bias, not always for commuting ones),
  Theorem 5 also covers the tensor-product bound and derives the direct sum
  from the eigenvalue formula, and Fig. 5 has a panel for biased measurements.
  After the review of Sec. VIII, the new Corollary 3 gives the optimal
  direct-sum bound for binary POVMs in any dimension, the Discussion no longer
  claims a tensor bound for POVMs, and the open questions are revised:
  (ii) and (iii) are partly answered (Corollary 3; Li–Qiao 2019 for three
  qubit bases), and (i) and (v) are stated more precisely. After the final
  review of the abstract and appendix, the abstract no longer claims the known
  optimality or "every sensible measure" and uses "commute" for attainment
  (pending Marcelo's approval), the introduction lists Proposition 3 and
  Corollary 3, and every numerical statement in the text is checked.
  After a referee-style review of the whole manuscript (October 25, branch
  `referee-revisions`), the title reads "Uncertainty *relations* …", the
  abstract (183 words in the current revision) says "bound" rather than "limit" and states strictness
  for strictly Schur-concave measures, the introduction credits Li–Qiao
  (arXiv:1802.04933) for the informal non-attainment observation and Rudnicki
  et al. (2014, Sec. III) for the $\alpha>1$ failure of the direct sum,
  Fig. 3 shows the closed-form Shannon bound $h((1+\sqrt{2c-1})/2)$
  (Sánchez-Ruiz 1998; KTW 2014), which is strictly stronger than $h(\sqrt c)$
  at every noncommuting angle and at least as strong as MU, Sec. V C quantifies
  the gap ($h(\sqrt c)\ge0.782\times$ the exact
  minimum, worst near $70^\circ$), and missing references were added (Bosyk
  et al. 2011, Walters 2016, biased joint-measurability criteria,
  Korzekwa–Lostaglio 2016).
  Not yet submitted. Previously submitted to *Communications Physics* (desk rejected Nov. 30, 2026)
  and updated in December 2026 for *Journal of Physics A: Mathematical and Theoretical*.

**Revision of December 2026** (*Journal of Physics A* preparation): `paper/main.tex`
uses IOP Publishing's official `iopjournal.cls` template (`\articletype{Paper}`,
`[anonymous]` option for double-anonymous review, `\funding`, `\data`, `unsrturl`
Vancouver bibliography with clickable DOIs/arXiv links, and
`\graphicspath{{figures/}{./}}` for flat-directory ScholarOne uploads), expands
the abstract's first mention of `POVMs`, adds keywords, Crossref-verified
DOIs for all 77 published bibliography entries, fixes `Conlon2026` (`$\Delta t$` and `eprint`
formatting), credits Rudnicki *et al.* (2014, Eq. (28)) alongside Baek *et al.* (2019, Cor. 1)
for Eq. (18), aligns the Introduction's non-attainment scope with Theorem 5, proves
analytically that $\alpha=2$ is the sharp upper cutoff for $H_\alpha(\sqrt c,1-\sqrt c)$
as $c\to1^-$, clarifies the obtuse Bloch-angle shared-detector regime in Proposition 4(iii),
adds the $\tfrac14$ factor and attainability condition to Proposition 5, moves Fig. 6(b)'s
ideal-angle markers to a right-hand twin axis, fixes the `renyi(alpha=0)` float64 support-count
bug and $\alpha\to1$ / $q\to1$ smoothing in `code/majorization.py`, and expands `code/verify_bounds.py`.

**Revision of October 26** (branch `commphys-revision`): `paper/main.tex`
(same structure and format) now credits Partovi for the non-attainment remark
and KTW for the anticommutator form of $c$ in any dimension, adds
Proposition 4 and Corollary 3 on imperfect detectors (detector bias, unlike
noise, can invalidate ideal-detector uncertainty bounds and the steering tests
built on them; the criterion is $\Lambda\le2\sqrt c$) with Fig. 6, presents
numerical evidence for the direct-sum Rényi form through $\alpha=2$ together
with an analytical proof at the endpoint, corrects the "22%" in Sec. VIII
to 28%, and adds the fixed-spectrum bound. See `paper/revision_notes.md`.

**Revision of November 1** (peer-review revision): the manuscript now has a
rewritten abstract and contribution statement, corrects the higher-dimensional
tensor-product attribution to FGG, gives a complete attainment criterion for
arbitrary commuting two-outcome qubit POVMs, distinguishes numerical Rényi
observations from analytical results, qualifies the Robertson–Schrödinger and
squeezed-parity statements, and adds a closed-form Werner steering analysis
with $\eta_*=(4+\sqrt2)/7$. The verification suite now contains 48 checks,
including independent tests of the new attainment and steering formulas.

**Five-point mathematical review (November 9):** the sharp Rényi eigenstate
threshold is now $\alpha=1/2$ for non-MUB angles, with a small-rotation proof and
stable numerical regression. The direct-sum Rényi discussion includes the
induced bound valid for every $\alpha>1$, including biased POVMs. The steering
comparison cites Yang–Qiao, Tavakoli, and Svegborn et al. and adds a calibrated
linear witness. Proposition 5 closes the unbiased equal-sharpness tensor-product
problem, and Proposition 6 gives the arbitrary-dimensional top-eigenspace
attainment criterion. Gilad Gour's affiliations and e-mail are now included.
The verification suite retains 48 checks, with these additions folded into the
existing theorem checks. See `paper/revision_notes.md`.

The applicant's letter of intent is in
[`GTIIT_Letter_of_Intent_Research_Statement.pdf`](GTIIT_Letter_of_Intent_Research_Statement.pdf).

---

## Research question

Take two binary measurements $M$ and $N$. What does majorization say about the
outcome statistics of all states, and how does it compare with
entropy-specific uncertainty relations?

A majorization uncertainty relation is one state-independent vector $\omega$ with

$$
p(\rho)\oplus q(\rho)\;\prec\;\omega \quad\text{or}\quad p(\rho)\otimes q(\rho)\;\prec\;\omega \qquad\forall\rho .
$$

Every Schur-concave function of $p\oplus q$ (or of $p\otimes q$) then gets a
bound from it at once: sums of Shannon and Tsallis entropies in the direct-sum
form, sums of Shannon and all Rényi entropies in the tensor-product form. A scalar relation such as Maassen–Uffink bounds only
one measure, but it can be sharper for that measure.

## Main results and what is new

Let $c=\max_{i,j}|\langle m_i|n_j\rangle|^2=\cos^2(\theta/2)$, where $\theta$ is
the (acute) Bloch angle between the two measurement axes.

**Theorem-by-theorem literature map.** The table below distinguishes the known
formula, optimality, or construction from the part contributed here (a new proof,
attainment criterion, closed-form evaluation, or physical application). In
particular, Theorem 4's novelty starts with the arbitrary-bias closed-form
evaluation, not the existing $S_k$ eigenvalue formula; Corollary 4's novelty is
the explicit ordered binary form, not the general flattened-vector construction.

| Paper | Statement | Prior work |
|---|---|---|
| Lemma 2 | The achievable set is an affine image of the ellipse $x^2-2xy\cos\theta+y^2\le\sin^2\theta$. Its boundary is traced by pure states. Equivalently, the covariance matrix of $(A,B)$ is positive semidefinite. | Known: Li–Qiao, Sci. Rep. 5, 12708 (2015); Abbott et al., Mathematics 4, 8 (2016); anticommutator form in Kaniewski–Tomamichel–Wehner, PRA 90, 012332 (2014). |
| Theorem 1 | $p\oplus q\prec\omega_\oplus=(1,\sqrt c,1-\sqrt c,0)$, and $\omega_\oplus$ is the lattice supremum. | The relation is the $d=2$ case of Rudnicki–Puchała–Życzkowski, PRA 89, 052115 (2014). Optimality and the saturating states: Li–Qiao, Ann. Phys. (Berlin) 531, 1900143 (2019), App. B.1. New here: only the derivation from the ellipse. |
| Theorem 2 | $p\otimes q\prec\omega_\otimes=(w,1-w,0,0)$, $w=(1+\sqrt c)^2/4$, also the supremum. | The vector is $Q^{(1)}$ of Puchała–Rudnicki–Życzkowski, J. Phys. A 46, 272002 (2013), and the vector of Friedland–Gheorghiu–Gour, PRL 111, 230401 (2013), built from the maximal partial sums. New here: only the observation that it is ordered, hence the supremum. |
| Proposition 1 | (i) No state attains $\omega_\oplus$ unless $[M,N]=0$. Eigenstates saturate $k=1,3$; bisector states saturate $k=2$. (ii) No state attains $\omega_\otimes$ unless $[M,N]=0$. | New as a proof. Li–Qiao, arXiv:1802.04933 (2018), already remarked informally that the partial sums of $\omega_\oplus$ are reached by different states; the tensor part was not found earlier. |
| Corollaries 1–2 | Shannon $h(\sqrt c)$, Tsallis ($\gamma>0$) and Rényi ($\alpha\le1$) bounds from the direct sum; Rényi bounds for all $\alpha$ from the tensor product. The induced direct-sum Rényi bound is $[2/(1-\alpha)]\log_2[(\sum_k\omega_k^\alpha)/2]$ for $\alpha>1$, including biased POVMs. | RPZ 2014 (direct sum and Eq. (28) induced $\alpha>1$ bound for projective measurements), PRZ/FGG 2013 (tensor), and Baek–Nha–Son (2019), Cor. 1 (general POVMs). |
| Proposition 2 | For $\alpha\le1$ the direct sum beats the tensor product; the direct-sum form fails at $\alpha=\infty$. | (i) is RPZ 2014, App. B; (ii): failure for $\alpha>1$ stated without proof in RPZ 2014, Sec. III; the explicit counterexample is new |
| **Theorem 3** | For $c<1$, every bound for a continuous strictly Schur-concave measure is strict. The tensor-product Rényi bounds are tight only at orders $0$ and $\infty$. | New in this generality. Shannon non-optimality of $H(\omega_\oplus)$ was shown numerically by Li–Qiao, arXiv:1802.04933. Numerical gap estimate: $h(\sqrt c)\ge0.782\times$ exact minimum over the sampled angles (worst near $70^\circ$), largest absolute gap $0.196$ bit near $74^\circ$. |
| Sec. V C | Comparison across the Rényi family with MU and the exact optimum. The exact Shannon minimum is $2h((1+\sqrt c)/2)$ for $\theta\le\bar\theta$, where $\sqrt{\bar c}\,\mathrm{artanh}\sqrt{\bar c}=1$, i.e. $\bar\theta\approx67.07^\circ$. Beyond $\bar\theta$ the minimiser moves continuously to an eigenstate, reached at $90^\circ$. The bisector is optimal up to $43^\circ$ ($\alpha=3/4$) and $80^\circ$ ($\alpha=1.2$), at all angles iff $\alpha\ge\alpha^\dagger\approx1.43$, and at no angle for $\alpha\le1/2$. | Exact qubit minimum: Ghirardi et al., PLA 317, 32 (2003). Crossover with MU at $81.3^\circ$: already reported numerically by Baek et al. (2019). The artanh condition for $\bar c$: Bosyk et al., PRA 84, 056101 (2011). The closed-form Shannon bound $h((1+\sqrt{2c-1})/2)$ (Sánchez-Ruiz 1998; KTW 2014) is strictly stronger than $h(\sqrt c)$ at every noncommuting angle and at least as strong as MU. $\alpha$-dependence of the minimiser: Zozor–Bosyk–Portesi (2013). The direct-sum Rényi expression is analytically established at $\alpha=2$ and otherwise reported as a numerical observation through $\alpha\le2$. Mixed orders via conditional majorization: Xiao–Fang–Gour, arXiv:1908.07694 (2019). |
| Theorem 4 | Closed-form optimal direct-sum bound $\omega_\oplus(M,N)$ for arbitrary unsharp **and biased** two-outcome qubit POVMs. State-dependent trade-offs can persist for jointly measurable pairs, while absolute entropy floors can also include measurement or classical post-processing randomness. The same calibrated vector yields bounds for the entire Tsallis family as a non-Shannon application. | Unbiased case: Baek–Nha–Son, Entropy 21, 270 (2019). New: bias, ordering (optimality), joint-measurability remark. |
| Proposition 3 | Complete qubit-POVM attainment criterion: never for non-commuting effects; for commuting effects, the same endpoint state must saturate both $S_1$ and $S_2$. Biased commuting effects can therefore still miss the bound. | New: the general commuting criterion and its proof; the biased counterexample illustrates the classical trade-off. |
| Proposition 4 and Corollary 3 | The ideal direct-sum majorization relation survives iff $\Lambda\le2\sqrt c$; this is generally not necessary for an individual entropic bound. The Werner analysis compares the exact Shannon threshold $\eta_{\rm S}\approx0.680568$ with the majorization-witness threshold $\eta_*=(4+\sqrt2)/7$ and with a calibrated linear witness detecting $w>1/\sqrt2$ for every nonzero efficiency in the exact-statistics limit. | New here; related loss-tolerant, imprecise-measurement, and setting-error-tolerant steering criteria are cited separately. Nonviolation of either sufficient entropic witness is not presented as an LHS proof. |
| Proposition 5 | Optimal tensor-product vector for unbiased qubit POVMs of equal sharpness: $S_1=(1+\eta\sqrt c)^2/4$, $S_2=(1+\eta)/2$, and $S_3=1-m_\eta(\sqrt c)$, with two analytical branches. The increments are already ordered. | New closed form and partial-sum maximizers for a case previously left open. |
| Theorem 5 | Theorems 1–2 hold for binary projective measurements on $\mathbb C^d$ with $c=\max\lVert P_iQ_j\rVert^2$, and $\omega_\oplus$ and $\omega_\otimes$ are attained iff $c=1$. Equivalently $c=\tfrac12+\tfrac14\lVert\{A,B\}\rVert$ with $A=2P-1$, $B=2Q-1$. | The direct sum follows from Baek et al. (2019) and $\lambda_{\max}(P+Q)=1+\lVert PQ\rVert$. The tensor-product vector itself is the binary case of the general FGG construction; new here are its explicit evaluation, the observation that it is already ordered, and the attainment analysis. Jordan's lemma gives the direct proof. The anticommutator form is related to Walters' formula $\lVert PQ+QP\rVert=\lVert PQ\rVert+\lVert PQ\rVert^2$ (arXiv:1604.00699). |
| Corollary 4 | Binary POVMs in any dimension: $\omega_\oplus=(S_1,S_2-S_1,1+S_1-S_2,1-S_1)$ with $S_1$ the largest eigenvalue of the four effects and $S_2=\max_{i,j}\lambda_{\max}(E_i+F_j)$; always ordered, hence optimal. Contains Theorems 4 and 5. | Follows from the eigenvalue formula of Baek et al. (2019); the explicit binary form is new. |
| Proposition 6 | The optimal direct-sum vector for binary POVMs in any dimension is attained iff a maximizing effect and maximizing cross-sum have intersecting top eigenspaces. | New necessary and sufficient spectral criterion. |
| Sec. VIII | Focused Discussion with one paragraph on photonic qubits, Malus's law, coherent-light polarization-ensemble tests, and detector-efficiency mismatch. The extended quantum-optics discussion and the former open question on light modes are preserved separately for future work. | See `paper/quantum_optics_future.md`. The current numerical appendix no longer reports light-mode or Robertson–Schrödinger simulations. |

## Repository layout

```
.
├── GTIIT_Letter_of_Intent_Research_Statement.pdf   letter of intent
├── README.md
├── code/
│   ├── majorization.py     core library (see below)
│   ├── verify_bounds.py    numerical check of every theorem and corollary
│   ├── make_figures.py     regenerates all figures of the paper
│   ├── requirements.txt
│   └── LICENSE             MIT license for the code
└── paper/
    ├── main.tex            manuscript (`iopjournal.cls` template for Journal of Physics A)
    ├── iopjournal.cls      official IOP Publishing journal article class file
    ├── orcid.pdf           ORCID badge asset bundled with `iopjournal.cls`
    ├── references.bib
    ├── revision_notes.md   revision history
    ├── quantum_optics_future.md  material reserved for future work
    ├── main.pdf            compiled manuscript
    └── figures/            generated by code/make_figures.py
```

### `code/majorization.py`

| Component | Purpose |
|---|---|
| `TwoOutcomePOVM` | General two-outcome qubit POVM $E_0=\tfrac12[(1+\mu)\mathbb 1+\eta\,\hat a\cdot\vec\sigma]$ |
| `lorenz`, `is_majorized` | Lorenz partial sums and majorization test |
| `least_concave_majorant`, `lattice_supremum` | Supremum of a set of vectors in the majorization lattice |
| `omega_direct_sum_projective`, `omega_tensor_projective`, `omega_direct_sum` | Closed-form bounds (Theorems 1, 2 and 4) |
| `omega_tensor_unbiased_equal` | Closed-form equal-sharpness noisy tensor-product vector (Proposition 5) |
| `renyi_direct_sum_bound`, `renyi_direct_sum_induced_bound`, `renyi_tensor_bound`, `tsallis_direct_sum_bound` | Entropic bounds, including the induced direct-sum Rényi bound for $\alpha>1$ |
| `omega_direct_sum_operators` | Exact optimal direct-sum bound for **any** POVMs in **any** dimension, computed as $S_k=\max_{\lvert J\rvert=k}\lambda_{\max}(\sum_{j\in J}K_j)$ |
| `min_entropy_sum`, `min_tsallis_sum`, `min_uncertainty` | Numerical minima of Rényi and Tsallis entropy sums over all qubit states, using a dense boundary grid and local refinement |
| `sanchez_ruiz_ktw` | Closed-form Shannon bound $h((1+\sqrt{2c-1})/2)$ (Sánchez-Ruiz 1998; KTW 2014), plotted in Fig. 3 |
| `bisector_shannon`, `critical_c` | Exact Shannon minimum $2h((1+\sqrt c)/2)$ in the bisector regime and the critical overlap $\bar c$ |
| `maassen_uffink`, `crossover_sqrt_c` | Comparison with the Maassen–Uffink bound |
| `commuting_attainment` | Necessary and sufficient same-endpoint attainment test for arbitrary commuting two-outcome qubit POVMs |
| `werner_conditional_entropy`, `click_mub_bound` | Closed-form Werner steering statistics and the corrected orthogonal click/no-click bound |

## Getting started

### Python

Requires Python 3.10 or later with NumPy, SciPy and Matplotlib.

```bash
cd code
pip install -r requirements.txt
```

On the group workstation these packages are already installed in the conda
environment `quantumcomputing` (the base environment has no NumPy):

```bash
conda activate quantumcomputing
```

### Verify the results

```bash
cd code
python verify_bounds.py
```

Expected output: every line prints `PASS`, and the script exits with status 0.
It takes a few minutes, most of it in the Sec. V C gap checks added in the
referee revision (48 checks in all).

```
[PASS] Bloch formula == Born rule
[PASS] Thm 1: omega_plus = (1, sqrt c, 1-sqrt c, 0) matches lattice supremum  (max deviation 4.68e-05)
[PASS] Thm 2: omega_times = (w, 1-w, 0, 0) matches lattice supremum  (max deviation 6.72e-05)
[PASS] Thm 4: POVM formula matches lattice supremum (and is already ordered)  (max deviation 3.82e-05)
[PASS] Thm 4 == eigenvalue formula S_k = max lambda_max(sum of k effects)  (max deviation 1.7e-15)
[PASS] Thm 5: omega_plus in d = 2, 4, 6 with c = max||P_i Q_j||^2 (all 150 instances have c < 1)  (max deviation 3.8e-15, c in [0.505, 0.999])
[PASS] Thm 5, degenerate case: common eigenvector => c = 1 and both optimal vectors are attained, including a noncommuting rank-two pair  (max deviation 2.7e-15, noncommuting example ||[P,Q]|| = 0.707)
[PASS] Thm 5 remark: c = 1/2 + ||{A, B}||/4 with A = 2P - 1, B = 2Q - 1 (d = 2..8, all ranks)  (max deviation 1.3e-15)
[PASS] Thm 5, tensor product: S_1 = w is attained at a top eigenvector of P_i + Q_j (d = 4, 6) and never exceeded by random states  (max deviation 2.4e-15, largest p_i q_j - w over random states -2.0e-02)
[PASS] Cor. 4 and Prop. 6: binary POVMs in d = 2..6: ordered direct-sum vector; top-eigenspace intersection criterion verified across random and degenerate rank-2 pairs  (max deviation 1.6e-15)
[PASS] Prop 1(i): no state attains omega_plus for non-commuting M, N  (min sup-distance 0.016)
[PASS] Prop 1(ii): no state attains omega_times for non-commuting M, N  (min sup-distance 0.021)
[PASS] Cor. 1-2: Shannon bounds are valid; H_inf bound -2 log2((1+sqrt c)/2) is tight
[PASS] Shannon minimum = 2h((1+sqrt c)/2) exactly iff theta <= theta_bar  (sqrt(c_bar) artanh sqrt(c_bar) = 1: c_bar = 0.6948, theta_bar = 67.07 deg)
[PASS] Sec. V C: beyond theta_bar the Shannon minimiser moves from the bisector to an eigenstate  (fraction of the way at 68, 70, 75, 80, 85, 89, 90 deg: 0.30, 0.51, 0.77, 0.89, 0.97, 1.00, 1.00)
[PASS] Sec. V C: bisector optimal up to ~43 deg (alpha = 3/4) and ~80 deg (alpha = 1.2), at all angles for alpha >= alpha_dagger only, at no angle for alpha <= 1/2  (alpha_dagger = 1.4314)
[PASS] Sec. V C: eigenstates are the global minimum for alpha <= 1/2, intermediate states for 1/2 < alpha < alpha*(c), and alpha* rises from ~1/2 (c -> 1) to alpha_dagger (90 deg)  (alpha* at 5, 20, 40, 60, theta_bar, 75, 85, 90 deg: 0.522, 0.597, 0.727, 0.914, 1.000, 1.114, 1.293, 1.431)
[PASS] Fig. 4: at 85 deg the bounds beat MU for alpha < 0.69 (direct) and 0.58 (tensor), at 60 deg for all alpha <= 1; max-entropy ratios 83%, 91%; direct-sum form fails above 2.1, 2.5  (crossings 0.6885, 0.5840; ratios 0.8328, 0.9134; failure orders 2.144, 2.460)
[PASS] Sec. V C: MUB values 0.872, 0.844; at theta = 0.1, 0.003 exact/h(sqrt c) = 1.09, 1.047 and h(sqrt c)/MU = 3.8, 7.3; eigenstates/exact rises towards 2  (exact/h 1.0902, 1.0472; h/MU 3.840, 7.349; eigen/exact 1.668, 1.820)
[PASS] Cor. 1-2: direct-sum Renyi (alpha <= 1), Tsallis (gamma > 0) and tensor Renyi bounds hold
[PASS] Prop 2(i): direct-sum Renyi bound >= tensor bound for alpha <= 1
[PASS] Prop 2(ii): the direct-sum form fails at alpha = inf
[PASS] Thm 3: all bounds strict for 0 < alpha < inf and gamma > 0; tight at alpha = 0 and inf  (smallest gap 9.0e-04, largest deviation at alpha in {0, inf}: 3.1e-16)
[PASS] Thm 4: Shannon, Tsallis and induced Renyi bounds hold for random unsharp/biased POVMs
[PASS] Sec. VI: jointly measurable pair still has S_2 < 1 + eta and an unattained bound  (Busch sum 1.980 <= 2, S_2 = 1.495 < 1.7, min sup-distance 0.022)
[PASS] Prop 3: omega_plus(M, N) is never attained for non-commuting effects, is attained for commuting unbiased ones, and is missed by a commuting biased pair  (biased example: min sup-distance 0.025)
[PASS] Prop 3(ii): same-endpoint criterion is necessary and sufficient for all commuting POVMs  (2000 random pairs: 1585 attained, 415 not attained, 0 mismatches)
[PASS] Fig. 5(b): with the bias of M the gap grows at 45 deg and is constant at 90 deg, 1 - h((1 + (sqrt 2 - 1)/2)/2)  (45 deg: 0.0027 -> 0.0359; 90 deg: 0.0312)
[PASS] Sec. VI: efficiencies (eta_H, eta_V) give mu = (eta_H - eta_V)/2, eta = (eta_H + eta_V)/2; a single detector gives |mu| + eta = 1
[PASS] Future optics note: (x, y) in E_theta iff the covariance matrix is PSD; the Robertson bound vanishes in the plane of the axes, and every pure qubit state saturates the Robertson-Schroedinger relation for these Pauli observables  (max |<[A, B]>| over in-plane states 0.0e+00, Robertson-Schroedinger gap of pure qubit states 4.4e-16)
[PASS] Future optics note: squeezed vacua approach joint eigenstates only for displacement along the anti-squeezed quadrature; the squeezed-direction expectation tends to zero  (<D Pi D^+> = 0.135, 0.763, 0.964 for r = 0, 1, 2)
[PASS] Future optics note: pi[Q(a) + Q(-a)] <= 1 + exp(-2|a|^2), with equality for the even cat state
[PASS] Future optics note: pseudospin operators obey the Pauli algebra; the squeezed vacuum is an s_z eigenstate
[PASS] Sec. VIII (iii): three qubit bases: S_k = k/2 + max|sum n_j|/2, sigma_x,y,z give the Li-Qiao vector, and the increments are ordered for 300 random triples
[PASS] Prop. 5 and Sec. VIII (i): closed-form equal-sharpness tensor vector matches the numerical supremum; S_3 = 0.955 at 90 deg, eta = 0.8 and exceeds the eigenstate/bisector values  (S_3 = 0.9550, eigenstate 0.9500, bisector 0.9528; 70 grid/random cases, max deviation 5.5e-08, max adjacent rise 0.0e+00)
[PASS] Prop 4(i): unbiased noise only adds uncertainty: p + q of (M, N) is majorized by that of the sharp measurements, state by state
[PASS] Prop 4(ii): p + q < (1, sqrt c, 1 - sqrt c, 0) for all states iff Lambda <= 2 sqrt c; otherwise the Landau-Pollak sum p_i + q_j exceeds 1 + sqrt c  (400 random POVM pairs, grid L2 below the exact S_2 by at most 1.2e-04)
[PASS] Prop 4(iii): Lambda = 2|mu| + 2 eta sqrt c for a shared detector pair (a.b >= 0); click/no-click detectors violate for eta_d < 1 when a.b >= 0, and survive above (1-sqrt c)/(1-sqrt(1-c)) when a.b < 0
[PASS] Fig. 6(b): click/no-click detectors lower min H(M)+H(N) below the ideal minimum at 30, 60, 90 deg for every eta_d < 1, and H(omega_plus(M, N)) remains a valid bound  (largest (true - ideal) -8.3e-05)
[PASS] Cor. 3 (steering): exact/majorization thresholds and calibrated linear benchmark  (eta_S = 0.680568419, eta_maj = 0.773459080; linear Werner expression = 2w for every tested efficiency)
[PASS] Fig. 6(a): low-eta_V thresholds, full-square checks and high-eta_V counterexample  (low thresholds 0.578, 0.211; H(0.9,1) = 0.998195879; high branch starts at 0.999671; full grid 81 x 81)
[PASS] Sec. on Renyi family: H_alpha(sqrt c, 1 - sqrt c) is a valid bound for every alpha <= 2 at all angles and fails above an angle-dependent order (approaching 2 as theta -> 0)  (failure orders at 5..89.9 deg: 2.001, 2.004, 2.021, 2.063, 2.144, 2.294, 2.460, 2.575)
[PASS] Sec. on Renyi family: eigenstates stop minimizing immediately above alpha=1/2; small-rotation regression is resolved with stable probabilities
[PASS] Review: h(w) >= 0.761 x exact minimum (worst near 70.7 deg); fixed spectrum |r| = r gives (1+r, 1-r+2r sqrt c, 1+r-2r sqrt c, 1-r)/2  (min ratio 0.7612 at 70.7 deg; fixed-spectrum deviation 7.5e-06)
[PASS] Sec. V C, Eq. (SR): h((1+sqrt(2c-1))/2) lies between max{h(sqrt c), MU} and the exact minimum at every angle, equals MU at 90 deg, and gives 0.601 vs 0.568 at 60 deg
[PASS] Sec. V C: h(sqrt c) >= 0.782 x exact minimum (worst near 70 deg); largest gaps 0.196 bit (direct sum, near 74 deg) and 0.217 bit (tensor); 0.128 bit at 90 deg  (ratio 0.7822 at 70.08 deg, gaps 0.1963 at 74.28 deg, 0.2174 at 75.20 deg, 0.1276 at 90 deg)
[PASS] Sec. V C: eigenstate value h(c) over the exact minimum is 1.67 and 1.82 at theta = 0.1, 0.003 rad  (1.6679, 1.8199)
[PASS] Theorem 5 proof: c = max ||P_i Q_j||^2 >= 1/2 for 300 random projector pairs, d <= 8

Crossover with Maassen-Uffink: sqrt(c) = 0.7585 (direct sum), 0.7700 (tensor)
   i.e. Bloch angle theta = 81.33 deg, 79.30 deg
```

The grid-based deviations (about $10^{-5}$) come from discretizing the state
space. The eigenvalue-based checks agree to machine precision. In the
dimension-$d$ test, pairs of projectors with a common eigenvector always have
$c=1$. Such a pair always exists for odd $d$ or unequal ranks, so the
non-trivial test uses even $d$ and rank $d/2$.

### Regenerate the figures

```bash
cd code
python make_figures.py      # writes ../paper/figures/*.pdf
```

All figure text is typeset by LaTeX (Matplotlib `text.usetex`), so regenerating
the figures needs a working `latex` with the `type1cm` package (both are in TeX
Live). The figures use journal style: Computer Modern fonts, closed axes boxes
and inward ticks on all four sides.

| Figure | Content |
|---|---|
| `achievable_set.pdf` | Ellipse of achievable $(\langle\hat m\cdot\vec\sigma\rangle,\langle\hat n\cdot\vec\sigma\rangle)$ and the saturating states |
| `lorenz.pdf` | Lorenz curves: $\omega_\oplus$ as the upper envelope of all states |
| `entropic_bounds.pdf` | $h(\sqrt c)$, $h(w)$, Maassen–Uffink and the exact minimum as functions of $\theta$ |
| `renyi_family.pdf` | Direct-sum, tensor-product and Maassen–Uffink bounds against the exact minimum across Rényi orders $\alpha$ |
| `povm.pdf` | Bound compared with the exact minimum for unsharp (a) and biased (b) measurements |
| `detector_bias.pdf` | Regions where ideal-detector majorization and Shannon bounds fail, and the corrected click/no-click bounds |

### Compile the paper

The manuscript uses IOP Publishing's official `iopjournal.cls` template (bundled
in `paper/`, alongside standard TeX Live packages such as `amsmath`, `amsthm`,
`natbib`, and `unsrturl.bst`). TeX Live is installed on the group workstation.
Because `\graphicspath{{figures/}{./}}` is set, the file compiles directly inside
`paper/`; when uploading LaTeX sources to IOP ScholarOne, flatten all files
(`main.tex`, `iopjournal.cls`, `orcid.pdf`, `references.bib`, and
`figures/*.pdf`) into a single directory as requested in IOP's guidelines.

```bash
cd paper
pdflatex main && bibtex main && pdflatex main && pdflatex main
# or: latexmk -pdf main.tex
```

If no LaTeX distribution is installed, [tectonic](https://tectonic-typesetting.github.io)
works without any setup. It downloads the packages it needs on first use:

```bash
conda create -p ./texenv -c conda-forge tectonic
./texenv/bin/tectonic paper/main.tex
```

## Roadmap

This follows the research plan: first the qubit case, then more general binary
measurements.

- [x] Qubit, projective measurements: optimal direct-sum and tensor bounds, attainability
- [x] Entropic consequences across Shannon, Rényi, Tsallis, min- and max-entropies
- [x] When the bounds are tight (Theorem 3) and comparison with entropy-specific relations
- [x] General two-outcome qubit POVMs (direct sum), relation to joint measurability
- [x] Binary projective measurements in dimension $d$
- [x] Binary POVMs in dimension $d$, direct sum (Corollary 4) and spectral attainment criterion (Proposition 6)
- [x] Optimal tensor-product bound for unbiased equal-sharpness qubit POVMs (Proposition 5)
- [ ] Optimal tensor-product bound for biased or unequally sharp qubit POVMs
- [ ] Binary POVMs in dimension $d$: simpler closed form for $\lambda_{\max}(E_i+F_j)$ and tensor product
- [ ] More than two measurements (qubit bases: $S_k$ explicit; ordering of the increments unproven)
- [ ] Quantum-optics extensions (reserved in `paper/quantum_optics_future.md` for a future article)
- [ ] Thesis write-up; preprint (arXiv), targeting *Journal of Physics A: Mathematical and Theoretical*

## Open items before submission

- Get Gilad's funding acknowledgement if applicable (comment note remains in `paper/main.tex`).
- Review the *Journal of Physics A* double-anonymous option (`\documentclass[anonymous]{iopjournal}` vs `\documentclass{iopjournal}` in `paper/main.tex`) and the generative-AI disclosure in `\ack{...}` with all co-authors, paste the same AI disclosure into the ScholarOne submission form (especially if `[anonymous]` is enabled, which hides `\ack{...}` in the PDF), and flatten `paper/figures/*.pdf` into the root upload folder before uploading to ScholarOne.
- Xiao, Fang & Gour, arXiv:1908.07694, was checked: the arXiv record currently
  lists no formal publication. Confirm with Gilad before submission in case a
  version is forthcoming.
- Data availability: the manuscript states that the data are available from the
  authors upon reasonable request. No repository link is included in the manuscript.

## License

The code in `code/` is released under the MIT license (`code/LICENSE`). The
manuscript and the other documents in this repository are not covered by it.

## Contact

Rui Zhu, rui.zhu@gtiit.edu.cn
