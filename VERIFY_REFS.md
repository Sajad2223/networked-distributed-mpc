# VERIFY_REFS.md — items requiring manual verification by the operator

| # | Item | Status |
|---|---|---|
| 1 | Automatica Guide for Authors: current abstract and page limits. Conservative defaults used in the meantime (abstract <= 200 words, <= 10 double-column pages incl. references). `% TODO-VERIFY` placed near `\begin{document}` in paper/main.tex. | OPEN |
| 2 | Author list and order; advisor and Clemson affiliation block in paper/main.tex (`% TODO: confirm author list and order`). | OPEN |
| 3 | DOIs were intentionally OMITTED from refs.bib rather than risk fabricating them (anti-hallucination, spec 6.4). All 28 entries are high-confidence canonical references (authors/title/venue/year). Operator: add verified DOIs if desired. | OPEN |
| 4 | THEORY.md Theorem 2 provides finite-time ultimate set + vanishing average cost instead of the spec's "nominal trajectories converge exponentially" (impossible in general under a hard plan-drift budget; see THEORY.md Section 8 Remark and red-team item R9). Operator sign-off requested. | OPEN |
| 5 | Negotiation performance results (Theorem N, Theorem 4) use assumption N5 (within-step reliable-but-quantized exchange rounds when p >= 2); safety theorems never use N5. Stated as a paper limitation. Operator sign-off requested. | OPEN |
| 6 | Tube layer uses the sanctioned rigid ellipsoidal-metric RPI fallback (Section 0 default 3) instead of the homothetic box tube, because benchmark A's discretized A_K has rho(|A_K|)=1.11>1 (integrator row) so the box-RPI is infeasible; A_K is Schur and the common-P contraction lambda=0.94/0.98<1 works. Operator APPROVED 2026-06-13 via in-session question. Documented in THEORY.md changelog and red-team R13. | APPROVED |
| 7 | Elsevier Highlights character cap: assumed <= 85 incl. spaces (`paper/submission/highlights.tex`; all current highlights <= 80). Confirm against current Elsevier author guidelines at submission time. | OPEN |
| 8 | Reference style: `elsarticle-harv` (Harvard author-year), alphabetical by author; "&" before the last of fewer-than-six authors, "et al." for six or more. Confirm this matches a current Automatica sample / Guide for Authors. | OPEN |
