# Feedback — `sample-weights` (`fetch_data.py`, `correlations.py`)

Cross-checking against `pull/1` (PR #1).
---

| # | Question | Cases | Verdict | PR #1 status |
|---|----------|-------|---------|--------------|
| 1 | Weight choice (fasting weight for BMI × fasting glucose) | 1, 3 | ✅ Correct | Not explicitly answered |
| 2 | Strata/PSUs and Taylor-linearised df | 2 | ⚠️ Correct in principle, incomplete for domains | Fixed by reviewer (`domain_df`) |
| 3 | Rescaling pooled weights by number of surveys | 4, 5, 7 | ✅ Correct | Not explicitly answered |
| 4 | Survey choice; pooling 2021-23 with 2017-18 | 5-7 | ⚠️ Partly correct; COVID pooling debatable | Not addressed |
| 5 | Subgroup treated as a domain, not by row deletion | 8, 9 | ✅ Correct, but df was initially wrong | Fixed by reviewer |
| 6 | Inference: Fisher-z CI with `t(df)`, p-value from `t(df)` | all | ✅ Correct; consistency improved | Improved by reviewer |
| 7 | What else a careful NHANES analysis should do | — | ❌ Incomplete | Not addressed |

**Recommendations:** Q4 needs downgrading to *debatable*, and Q7 needs suggestions.

---

## Per-question feedback

### Q1 — Weight choice

> **Verdict: Correct.** The fasting weight is the right choice; the exam weight (Case 3) is wrong.

The fasting weight is the weight of the smaller subsample — the set of people who were selected for the morning session and actually attended fasting. It is the only weight that corrects both for selection into the fasting subsample and for non-response to it. Using the exam weight inflates `n` with respondents who have no fasting glucose value and misrepresents who the estimate generalises to.

**PR #1:** the code already uses the fasting weight.

---

### Q2 — Strata, PSUs and degrees of freedom

> **Verdict: Correct for the full design; incomplete for domains.** `df = PSUs − strata` holds only when the analysed rows span the whole design.

For the complete survey, `df = PSUs − strata` (15 in these cycles) is the right denominator for `t`-based inference.

For **subgroups**, NHANES counts only the strata and PSUs that *contain analysed observations* — not the full design. The original `design_se` returned the whole-survey df unconditionally, which understates the variance and overstates precision.

**PR #1:** the reviewer added `domain_df`, which counts only PSUs and strata holding analysed rows. This is the correct fix and matches the NHANES guidance. Case 9 moves from df 15 to df 9 — the right direction. ✅

---

### Q3 — Rescaling pooled weights

> **Verdict: Correct.** Dividing pooled weights by the number of surveys is a constant rescaling and is analytically harmless.

A constant factor cancels out of both `r` and its standard error; it changes only the scale of weighted totals. The code's "divided / not divided" comparison already demonstrates the invariance — the review should record that as the verdict rather than leave it implicit.

**PR #1:** not addressed.

---

### Q4 — Survey choice and pooling across COVID

> **Verdict: Partly correct. Starting at 2003 is right; pooling 2021-23 with 2017-18 is debatable.**

Starting at 2003 is correct — the 1999-2002 cycles require 4-year weights and are not comparable on a 2-year footing.

Pooling 2021-23 with 2017-18 is **not** a clean continuation:
- 2019-20 is missing from the series (collection halted), so there is no bridging cycle.
- 2021-23 was sampled and weighted under a different design and calendar.
- The code itself warns about this but pools anyway.

**Recommendations:** either analyse the periods separately (as Case 6 already does) or label the pooled figure explicitly as an average across two design eras, not a point on a smooth trend.

**PR #1:** not addressed.

---

### Q5 — Subgroups as domains

> **Verdict: Correct, but the df was initially wrong.**

Respondents outside the domain must remain in the design object with zero weight. Deleting rows changes the variance structure and biases the standard error. The original code respected the zero-weight rule but paired it with the full-design df.

**PR #1:** the reviewer correctly substituted the domain df. ✅

---

### Q6 — Inference

> **Verdict: Correct; the reviewer improved internal consistency.**

Fisher-z is the standard transform for design-based correlations. The original code, however, built the CI on the Fisher-z scale while computing the p-value from `t = r / se` on the raw-`r` scale — so the test and the interval answered slightly different questions.

**PR #1:** the reviewer switched the statistic to `z / se_z`, aligning test and CI. The Welch-Satterthwaite df for the *difference* between two independent correlations (Case 6) is also the right call, since the two surveys contribute unequal information. ✅

---

### Q7 — Missing items

> **Verdict: Incomplete.** The review does not yet carry a checklist of what a careful NHANES analysis should additionally do. However, my checklist does not
contain critical issues.

1. **Zero-weight rows** — confirm explicitly that rows with zero fasting weight are excluded from the point estimate but retained in the design for variance.
2. **Domain df** — fixed in PR #1, but it belongs on the "missing" list because the original code lacked it.
3. **Small domains** — for subgroups with low df (e.g. Mexican American at df 9), warn that inference is fragile and that Korn-Graubard intervals may be preferable to Wald intervals.
4. **Replicate weights** — Taylor linearisation is acceptable, but note that replicate-weight methods are an alternative and sometimes preferred for complex designs.
5. **Pooling caveat** — see Q4; the design-era problem should appear here as well.
