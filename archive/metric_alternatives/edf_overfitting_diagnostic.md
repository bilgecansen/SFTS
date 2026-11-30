# EDF / overfitting diagnostic — main BBS GAM models

**Question.** With 8 bioclim variables across four model types, do the decomposed
and SVC models overfit — too many parameters for the per-species sample size? Do
we need to select `k`, the way Oedekoven et al. (2017) capped EDF?

**Short answer.** No. Penalized fitting (`bam`, `method="fREML"`) spends only a
small fraction of the nominal parameter budget; realized `edf/n` is ~0.10
(decomposed) and ~0.12 (SVC) at the median, the SVC random slopes are shrunk to
17% of their nominal footprint, and out-of-sample skill *increases* with model
complexity. If anything the opposite mild issue appears — for data-rich species
the default `k` is slightly *binding* (under-flexible), not over-flexible.

Diagnostic script: `scratchpad/edf_diagnostic.R`; results: `data/edf_diagnostic.rds`.

---

## 1. How Oedekoven et al. (2017) selected k

Their k-selection (via an EDF cap) targeted a **single term — the space–time
tensor smoother** `fs(east, north, t)`:

- temporal TPRS: **EDF ≤ 5**, actual value chosen by built-in CV below the cap;
- spatial TPRS: **EDF ≤ 25**, found "by trial and error";
- the spatial cap was **scaled by `propM`** (proportion of Britain retained for
  that species) — a data-availability discount;
- for the near-degenerate cuckoo (96% zeros) both caps were **halved** to
  suppress edge effects.

Two choices that matter for us:

1. They did **not** cap `k` on the weather smooths — those were plain `s(W)` at
   default `k`, left to penalization.
2. They **never decomposed more than one weather covariate per model** (of three),
   explicitly "to avoid overfitting and complexity of interpretation" (p. 1693).

**Implication for our design.** Their entire EDF-capping apparatus targets a term
our four main models do not contain — the space–time smoother is our *scratchpad
tensor alternative*, not the main spec. So their k-selection does not map onto
static / dynamic / decomposed / svc. There is no missing knob; the relevant
question is simply whether penalization is controlling realized complexity, which
we test directly below.

---

## 2. Model structure and nominal parameter budgets

Climate variables: `bio2, bio3, bio5, bio8, bio9, bio15, bio16, bio18` (8).
Controls: `elevs + party_hours` (linear). Site identity (random intercept +
per-population residual slopes) appears **only in SVC**. Default `k = 10` ⇒ 9
basis functions per smooth.

| model | terms | nominal (unpenalized) coefs |
|---|---|---|
| static | 8 smooths of `bioX_spatial` | 75 |
| dynamic | 8 smooths of raw `bioX` | 75 |
| decomposed | 24 smooths (8 × {spatial, temporal, residual}) | 219 |
| svc | 16 smooths (spatial+temporal) + 1 random intercept + 8 residual random slopes | ~354 @ 23 strata |

The SVC random-effect block is `(1 + 8) × n_strata` coefficients — the part that
looks most alarming on paper.

## 3. Sample sizes (training, year < 2011)

Data aggregated to **(strata, year)** means per species — this is the GAM's `n`.

- Training span: **29 years, 1982–2010**.
- `n_rows` (the GAM sample size): median **491**, IQR 181–1592, 5th pctile 44,
  min 26, max 4188.
- `n_strata`: median **23**, IQR 9–68.
- 334 species pass the filters; **293** yield fits (rest have < 5 strata).

So nominal svc coefs (~354) exceed `n` for the smaller-sample half of species —
which is exactly why the *realized* (penalized) EDF, not the nominal count, is
the quantity that matters.

---

## 4. Diagnostic

For each species we fit all four models on the training data and record, per
model:

- `total_edf = sum(m$edf)` — effective number of parameters after penalization;
- `edf/n` — the overfitting yardstick (want comfortably below ~0.3–0.5);
- `max_sat` — max over spline smooths of `edf / basis dim`; ≈1 means `k` is
  binding (the *opposite* concern, under-flexibility);
- `re_edf` — EDF spent on `bs='re'` terms (SVC only).

No test predictions are involved; this is purely about model complexity on the
training fit.

---

## 5. Results (293 species)

### Realized EDF is a small fraction of nominal

| model | nominal coefs | realized total EDF (median [IQR]) | **edf/n** median | 95th | 99th | max |
|---|---|---|---|---|---|---|
| static | 75 | 40 [24–58] | 0.06 | 0.14 | 0.18 | 0.21 |
| dynamic | 75 | 24 [18–33] | 0.04 | 0.15 | 0.21 | 0.25 |
| decomposed | 219 | 63 [46–83] | **0.10** | 0.32 | 0.45 | 0.65 |
| svc | ~354 | 81 [48–165] | **0.12** | 0.29 | 0.44 | 0.61 |

Decomposed uses < 30% of its nominal budget; SVC even less. Share of species with
`edf/n > 0.5`: decomposed 0.7%, svc 0.3% (static/dynamic 0%).

### SVC random slopes are heavily shrunk

The random intercept + 8 residual slopes have a nominal footprint of `9 × n_strata`.
Realized EDF is **17% of that** (median): `re_edf` median 43 [18–121] vs a fixed
(spline) EDF of 36 [28–46]. The ridge penalty shrinks each per-population slope
hard toward the global effect rather than fitting it freely.

### The thin tail is bounded, not degenerate

The largest `edf/n` values are the smallest-sample species sitting on the filter
floor (5–6 strata, n ≈ 54–99):

| model | worst species | n | n_strata | total_edf | edf/n |
|---|---|---|---|---|---|
| decomposed | 3270 | 68 | 6 | 44.5 | 0.65 |
| svc | 4010 | 54 | 5 | 32.8 | 0.61 |

~11–13% of species exceed `edf/n = 0.25`; nothing exceeds ~0.65, so no model is
unidentified. Every one of these is still scored **out of sample**
(test 2011–2020), which independently penalizes overfitting.

### The real (mild) issue is the opposite — `k` binding for data-rich species

Spline saturation *rises* with sample size (decomposed model):

| n_rows | species | median max saturation | median # smooths > 0.8 |
|---|---|---|---|
| <150 | 32 | 0.38 | 0 |
| 150–500 | 96 | 0.68 | 0 |
| 500–1500 | 79 | 0.86 | 1 |
| >1500 | 86 | **0.95** | 6 |

For large-n species the climate smooths use nearly all of their default `k = 10`
budget — they would take *more* flexibility if offered. That is under-flexibility,
not overfitting.

---

## 6. Verdict and decision

**We are not overfitting.** Three independent lines of evidence:

1. Penalization holds realized `edf/n` at ~0.10 (decomp) / ~0.12 (svc); the scary
   nominal counts (219, ~354) overstate real complexity threefold or more.
2. The SVC per-population random effects — the most suspect part — are shrunk to
   17% of their nominal footprint.
3. Out-of-sample skill *increases* monotonically with complexity (species-wide
   0.49 → 0.67 → 0.79 → 0.84 across static → dynamic → decomposed → svc), which is
   the signature of real signal, not overfitting. The near-zero population-level
   result is likewise not an overfitting artifact — a less-flexible model would
   not score higher there.

**Decision: no structural change; report this diagnostic as the overfitting
check.** It answers the objection Oedekoven et al. themselves flag ("addressed in
the usual way via testing model selection tools," p. 1701), and their EDF caps
targeted a term our main models don't have.

Optional refinements (sensitivity checks only, not adopted):

- **Thin tail** (~11% of species, `edf/n > 0.25`): tighten the filter to a minimum
  n / strata count, or apply a `propM`-style `k` discount. Worst case is still
  identified and out-of-sample tested, so this is a robustness check, not a fix.
- **Data-rich species** (`k` saturating at ~0.95): raise `k` on the climate
  smooths. Under REML this mostly costs compute; out-of-sample skill is unlikely
  to move.

---

*Reproduce:* `Rscript scratchpad/edf_diagnostic.R` → `data/edf_diagnostic.rds`;
tail statistics in `scratchpad/edf_tail.R`.
