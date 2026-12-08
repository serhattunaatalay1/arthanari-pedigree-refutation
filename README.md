# Exact Rational Counterexample ($n = 8$) and Lean 4 Audit Refuting Arthanari's Pedigree Polytope Membership Theorem

**Author:** Serhat Tuna Atalay  
**Date:** December 2026  
**Targets:**
- T. S. Arthanari, *Lean 4 Machine-Verified Proof of P = NP via the Pedigree Polytope Membership Problem*, [arXiv:2606.03194](https://arxiv.org/abs/2606.03194) (June 2, 2026) — Theorem 6.10 / Problem 6.2
- T. S. Arthanari, *An Efficient, Lean 4 Verified Necessary and Sufficient Condition for Membership in Pedigree Polytopes*, [arXiv:2610.15914](https://arxiv.org/abs/2610.15914) (October 11, 2026) — Theorem 4.9 / Problem B.1
- Lean 4 Repository: `TiruArt/Pedigree-Polytopes-Lean4` (audited at `main`, commit `c50be42`, November 2, 2026)

## Summary

Both `arXiv:2606.03194` and its updated follow-up `arXiv:2610.15914` claim that for $X \in P_{\mathrm{MI}}(n)$ with $X/(n-1) \in \mathrm{conv}(P_{n-1})$, membership $X \in \mathrm{conv}(P_n)$ holds if and only if the multicommodity flow LP $\mathrm{MCF}(n-1)$ achieves $z^* = z_{\max}$.

We refute this claim on two independent fronts:

1. **Exact Rational Mathematical Counterexample at $n = 8$:** We give an explicit $17$-coordinate vector $X \in \mathbb{Q}^{\tau_8}$ (all denominators $\le 32$) verified in exact `fractions.Fraction` arithmetic to satisfy:
   - $X \in P_{\mathrm{MI}}(8)$,
   - $X/7 \in \mathrm{conv}(P_7)$ (explicit convex combination of $7$ valid $7$-pedigrees),
   - $X \notin \mathrm{conv}(P_8)$ via a 3-line separating inequality $f(P) \le 1$ (verified over all $7!/2 = 2{,}520$ valid $8$-pedigrees) with $f(X) = 39/32 = 1.21875 > 1$,
   - All FAT stages $F_4, F_5, F_6, F_7$ feasible with **zero rigid edges and zero dummy edges** ($R_4 = R_5 = R_6 = R_7 = \emptyset$),
   - Exact rational optimal objective **$z^* = 1 = z_{\max}$** for $\mathrm{MCF}(7)$ (Problem 6.2 / Problem B.1).
   *(Note: In the optimal $\mathrm{MCF}(7)$ flow, even Lemma 4.4 / 6.4 fails because Problem 6.2 / B.1 does not enforce per-commodity $P_{\mathrm{MI}}$ constraints; we also note transparently that if Problem B.1 is modified beyond the published papers to add per-commodity $P_{\mathrm{MI}}$ constraints, $z^*$ drops to $25/32$ on this particular $X$, though the inductive proof of Lemma 4.6 still breaks at intermediate layer $6$.)*

2. **Previously Unreported Lean 4 Degeneracy Bugs (Still Present in November 2026 `main`, Commit `c50be42`):**
   While GitHub Issue #1 (June 2026) caught the `True`/opaque-axiom chain in `N_PEqualsNP.lean`, the author's October–November 2026 revision (`arXiv:2610.15914` + `AxiomCheck.lean`) still passes Lean 4's kernel on a false theorem because:
   - `N_LayeredNetworkTypes.lean:97,197` (`MCFFeasible`) hard-codes `src_node_val : ∀ s ∈ commodities, X s.src = 1` and `src_val : ∀ s ∈ commodities, X s.arc_head = 1`, excluding **every fractional point** at layers $k$ and $k+1$. (`N_Sufficiency.lean:78-80` picks a single commodity and invokes `packability_corollary`; `VN_MCF_Assembly.lean:68-73` likewise takes `X u = 1` and `X v = 1` as external hypotheses.)
   - `N_LayeredNetworkTypes.lean:42-43` (`LayeredNetwork.arc_valid`) requires every pair of active consecutive-layer nodes to satisfy `u ∈ generators v`, which fails even for valid $5$-pedigrees using base edges at layer $5$.

## Verification

Zero-dependency pure Python 3 exact rational verifier (exact Two-Phase Simplex + exact Edmonds–Karp + exhaustive 2,520-pedigree check):

```bash
python3 anc/verify.py
```

## Files
- [`main.tex`](main.tex) — Complete self-contained LaTeX refutation note (arXiv-ready).
- [`anc/verify.py`](anc/verify.py) — Standalone exact rational Python 3 verification script.
- [`LICENSE`](LICENSE) — MIT License.
