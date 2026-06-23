# Why a per-mutant "Shannon ratio" from a single component is ill-defined

**Question considered:** Can we produce a Shannon-ratio value *per mutant* by using only the
`−p·log₂p` term for the single amino acid present at a position (rather than summing over all
amino acids), and use that to build mutant-specific epitope plots?

**Conclusion:** No. A single Shannon term is not an entropy, is mathematically ambiguous, and
yields no meaningful ratio. The correct way to exploit per-amino-acid detail is a multi-task
auxiliary target that uses the **whole** distribution. The reasoning is below.

---

## Background: what the Shannon ratio actually is

Per antigen position, sequencing gives a frequency distribution over amino acids
`p = (p₁, …, p₂₀)` (counts ÷ total). The Shannon entropy of that position is

```
H = − Σᵢ pᵢ · log₂ pᵢ          (sum over ALL amino acids)
```

and the score is a ratio of two such entropies, `Shannon_ratio = H_pre / H_post`
(control-antibody library ÷ test-antibody library). High ratio = diversity collapsed under the
test antibody = the position is constrained = epitope.

The proposed idea replaces each entropy `H` with a **single summand** `−pᵢ·log₂pᵢ` for one
amino acid. That breaks in four independent ways.

---

## 1. Entropy is a property of a distribution, not of a single outcome

Shannon entropy quantifies uncertainty **across all possible outcomes**. It is defined only over
the complete distribution `{p₁,…,p₂₀}`. A single term `−pᵢ·log₂pᵢ` is one summand of that sum;
it is **not** an entropy and carries no information-theoretic meaning on its own. "The entropy of
one amino acid" is a category error — there is no uncertainty to measure with a single outcome.

## 2. The single term is non-monotonic and two-to-one (ambiguous)

Consider `f(p) = −p·log₂p`:

| p | f(p) |
|------|------|
| 0.00 | 0.000 |
| 0.05 | 0.216 |
| 0.10 | 0.332 |
| 0.20 | 0.464 |
| **0.37 (1/e)** | **0.531 ← maximum** |
| 0.50 | 0.500 |
| 0.73 | 0.332 |
| 0.95 | 0.070 |
| 1.00 | 0.000 |

`f(p)` rises from 0, peaks at `p = 1/e ≈ 0.37`, then falls back to 0. Therefore:

- **Non-monotonic:** a larger `p` does *not* imply a larger value.
- **Two-to-one:** `f(0) = f(1) = 0`, and every value in `(0, 0.53)` corresponds to **two**
  different frequencies — e.g. `f(0.10) ≈ f(0.73) ≈ 0.33`.

So the same single-term value is produced by a position where the amino acid is **rare (10%)**
and one where it **dominates (73%)** — opposite biology, identical number. The component cannot
even be inverted to recover "how present is this amino acid," let alone interpreted.

## 3. A ratio needs two well-defined quantities

`Shannon_ratio` is meaningful because it divides two entropies, each a faithful summary of a full
distribution. Replace each by a single ambiguous term and you divide two non-entropies: the
result inherits the ambiguity of both and has **no relation to diversity collapse**. The entire
biological meaning — *selective constraint = loss of diversity under selection* — evaporates,
because no diversity is being measured.

## 4. Even if it were well-defined, it is secretly the double-mutation problem

A Shannon plot is the output of a **single-mutation scan of a background**. A *per-mutant* plot
would require scanning the **mutant** background — which, relative to wild-type, is **two
mutations at once**. That is epistasis, which the single-background experiment never measured.
So there is no data to support a mutant plot either, independent of the math above.

---

## The correct alternative: multi-task auxiliary learning

The impulse — "use the per-amino-acid detail, not just the collapsed number" — is good. The
mathematically valid way to act on it is to use the **entire per-amino-acid profile** (all `pᵢ`,
or the full enrichment vector) as a **multi-task auxiliary target** for the model:

- **Main head:** predicts the per-residue epitope score (`Shannon_ratio`) — the deliverable.
- **Auxiliary head (training only):** predicts the full per-amino-acid profile at each residue.

This uses **all** components (the whole distribution — the object entropy is actually defined
over), respects the math, and feeds the rich per-mutation detail into the shared representation
to improve generalization — without inventing a meaningless per-mutant scalar and without the
double-mutation assumption. It is *addition, not replacement*: more signal per antigen, no
fabricated data.

---

## One-line summary

> A single Shannon component is not an entropy, is two-to-one ambiguous (rare vs. dominant give
> the same value), and produces no meaningful ratio. Per-amino-acid detail should enter the model
> through a multi-task auxiliary head over the **full** profile — not through a per-mutant ratio.
