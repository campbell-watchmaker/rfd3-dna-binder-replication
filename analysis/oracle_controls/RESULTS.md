# Results — ΔminPAE on natural DNA-binding controls

128 folds (8 proteins × 8 DNA targets × 2 oracles), all MSA-free, all on the
default A10G. **128/128 runs SUCCEEDED, 0 failures, 0 scoring errors.**

Realised GPU spend **$4.06** over 3.0 GPU-h — rf3 $1.38 for 64 folds
(**$0.022/fold**), protenix $2.68 (**$0.042/fold**). That is well under the
~$0.06/$0.13 historical per-run averages these were budgeted against, because
these complexes are small (108–286 tokens) and carry no MSA. Worth recording for
sizing the real specificity block: at rf3's measured rate, a 73-design × 46-target
all-by-all (3,358 folds) is roughly **$75**.

Figure: `figures/oracle_controls/oracle_controls.png`
Data: `results/oracle_controls/{rf3,protenix}_{folds,summary}.csv`

## rf3

| protein | class | on-target minPAE | ΔminPAE | spread | argmin | on own site |
|---|---|---|---|---|---|---|
| Zif268 | specific | **1.07** | +1.60 | 8.55 | zif268_site | yes |
| MAX_bHLH | specific | **2.15** | +1.83 | 4.12 | ebox | yes |
| LambdaRep | specific | **3.87** | +1.93 | 6.01 | lambda_OL1 | yes |
| Engrailed | specific | **3.88** | +0.26 | 10.18 | hd_taatta | yes |
| TBP | specific | 15.73 | −2.16 | 2.27 | scramble | no |
| Sac7d | non-specific binder | — | — | 4.54 | scramble (6.60) | n/a |
| GFP | non-binder | — | — | 1.89 | (15.72) | n/a |
| Ubiquitin | non-binder | — | — | **0.94** | (16.23) | n/a |

**argmin hit rate 4/5**, against 0.62 hits expected if the panel-wide minimum
fell at random (8 targets, 5 TFs).

## protenix

| protein | class | on-target minPAE | ΔminPAE | spread | argmin | on own site |
|---|---|---|---|---|---|---|
| Zif268 | specific | 0.52 | +0.72 | 6.63 | zif268_site | yes |
| Engrailed | specific | 0.82 | +0.14 | 3.63 | hd_taatta | yes |
| MAX_bHLH | specific | 0.77 | −0.06 | 3.10 | polygc | no |
| LambdaRep | specific | 7.90 | −3.40 | 5.37 | ebox | no |
| TBP | specific | 8.84 | −0.09 | 4.07 | prnp | no |
| Sac7d | non-specific binder | — | — | 5.01 | ebox (**0.61**) | n/a |
| GFP | non-binder | — | — | 4.34 | (9.75) | n/a |
| Ubiquitin | non-binder | — | — | 2.07 | (**5.78**) | n/a |

**argmin hit rate 2/5.**

## Class separation on absolute minPAE

Best minPAE achieved anywhere on the panel, binders vs non-binders:

| oracle | binders | non-binders | gap | gap excluding TBP |
|---|---|---|---|---|
| rf3 | 1.07 – 13.57 | 15.72 – 16.23 | **+2.15 Å** | **+9.12 Å** (1.07–6.60) |
| protenix | 0.52 – 8.75 | 5.78 – 9.75 | **−2.97 Å** (overlap) | +1.28 Å (0.52–4.50) |

Under protenix, Sac7d — the sequence-*non*-specific binder — attains the lowest
minPAE of any protein in the panel (0.61 Å), and ubiquitin (a non-binder,
5.78 Å) scores better than λ repressor does on its own operator (7.90 Å).

## What this does and does not establish

Reported plainly:

- On rf3, the three protein classes separate on the two axes the design
  predicted: specific TFs reach low on-target minPAE with large panel spread
  (4.1–10.2 Å), non-binders sit high with the smallest spread (0.94, 1.89 Å),
  and the panel-wide argmin lands on the correct cognate site for 4 of 5 TFs.
- On protenix, they do not separate: the binder/non-binder ranges overlap, and
  argmin is 2/5.
- ΔminPAE magnitudes are small in absolute terms even where the ranking is
  correct (rf3: +0.26 to +1.93 Å). The paper's absolute thresholds should not be
  carried over; the identical Zif268 complex scores minPAE 1.07 on rf3 and 0.52
  on protenix, so these scales are not interchangeable.

Two caveats that were predicted in advance and are not post-hoc excuses — both
are recorded in `curated_controls.json` from before any fold was run:

- **TBP was flagged as a stress test, not an easy positive.** It reads the TATA
  box entirely through the *minor* groove and kinks the duplex ~80°, and
  AF3-class predictors are biased toward B-form DNA. It fails on both oracles
  (rf3 on-target minPAE 15.73, i.e. in the non-binder range). This bounds the
  claim: the metric works for major-groove readers, which is the mode rfd3na's
  ori-token + H-bond conditioning targets, and says nothing about minor-groove or
  shape readout.
- **Zif268 is near-certainly in both models' training sets** (it is among the
  most-deposited protein–DNA complexes). It is a strong positive control but a
  weak test of generalisation, so the 4/5 should not be read as a
  generalisation estimate.

Sample size is 5 specific TFs; 4/5 vs 0.62 expected is suggestive, not a
precise hit-rate estimate.

## Follow-up: why are the absolute minPAE values high, and does it matter?

Only Zif268 (1.07 Å) clears the paper's own `minPAE < 1.25` gate; MAX (2.15),
λ repressor (3.87) and Engrailed (3.88) do not, despite all three ranking their
own cognate site first. Three candidate causes were tested or resolved.

**Tested — neither MSA nor best-of-N explains it** (rf3, on-target folds):

| protein | baseline | 5 diffusion samples | Δ | + deep MSA | Δ |
|---|---|---|---|---|---|
| Zif268 | 1.07 | 1.07 | +0.00 | **0.96** | −0.11 |
| MAX_bHLH | 2.15 | 2.15 | +0.00 | — | — |
| LambdaRep | 3.87 | 3.82 | −0.05 | — | — |
| Engrailed | 3.88 | 3.88 | +0.00 | — | — |

baseline = no MSA, 1 diffusion sample (the 64-fold panel config).

Both arms were verified to have actually taken effect rather than silently
no-op'd: the 5-sample runs produced 5 sample directories, and their ranking
scores span 0.8456–0.8458 — the samples are **near-degenerate**, which is why
best-of-N buys nothing. The MSA arm used a genuine 2.9 MB a3m with real UniRef
homologs at ~81% identity, so −0.11 Å is what a deep alignment is worth here,
not an artifact of an empty alignment.

**Resolved from the paper — the actual divergence is templating.** Sehgal et al.
computed their native-TF minPAE benchmark "with the protein templated and run in
**single-sequence mode**", and the specificity block's all-by-all is templated
too (the only place templates are used in their pipeline: "the most recent AF3
prediction before the all-by-all folding was used as the template for the
protein chain").

So our MSA-free choice *matches* the paper. What differs is that we did not
template the protein chain. Templating supplies the protein fold, so minPAE
reflects interface confidence rather than carrying fold uncertainty — which is
the remaining explanation for the offset, by elimination. rf3 supports it
(per-chain CIF as a `path` component plus `template_selection`, mixable with
`seq` components), so this is directly testable and cheap. **Untested as of this
writing.**

**Why the ranking result stands regardless.** The discrimination reported above
was obtained under a config whose absolute values move by ≤0.11 Å under both a
deep MSA and 5× sampling. The 4/5 argmin rate and the +9.1 Å class gap are
therefore not artifacts of an under-powered fold setup. What the offset does
mean is narrower and already stated: **the paper's absolute thresholds must not
be carried over to rf3 outputs** — `minPAE < 1.25` would reject 4 of 5 genuine
TFs here. Note also that `ΔminPAE > 0`, which the paper reports as the criterion
that "enriched for successful designs experimentally", is satisfied by 4/5 TFs on
rf3 and 2/5 on protenix.

Absolute minPAE values for the paper's own native TFs are in Fig. S3, which is
403-locked on bioRxiv, so we cannot yet say whether 1–4 Å is normal under their
templated protocol.

## Templated arm — templating improves ΔminPAE but does NOT close the absolute offset

Run for **LambdaRep and Engrailed only** (the two TFs at ~3.9 Å where the offset
hypothesis actually bites), full 8-target rows so ΔminPAE and argmin stay
computable, plus Zif268 as a plumbing check. Templates are the protein chain of
each protein's own prior untemplated *prediction* — see
`make_predicted_templates.py` for why a prediction and not the crystal chain.

| protein | on-target minPAE | | ΔminPAE | | argmin | in-motif |
|---|---|---|---|---|---|---|
| | untempl. | **templ.** | untempl. | **templ.** | | |
| Zif268 | 1.07 | **1.05** | +1.60 | — | ✓ | yes |
| LambdaRep | 3.87 | **2.94** | +1.93 | **+3.43** | ✓ | yes |
| Engrailed | 3.88 | **3.99** | +0.26 | **+0.72** | ✓ | yes |

- **Absolute minPAE: not explained.** LambdaRep improved 0.93 Å but remains at
  2.94, still well above the paper's `minPAE < 1.25` gate. Engrailed got slightly
  *worse* (+0.11). So templating is not the source of the offset either.
- **ΔminPAE: improved for both.** +1.93 → +3.43 (LambdaRep) and +0.26 → +0.72
  (Engrailed). Discrimination went up, not down.
- **No confidence-for-discrimination trade.** argmin held at 3/3 and all three
  on-target interfaces stayed inside the motif window (100%, baseline 45.8%), so
  the ΔminPAE gain is not templating simply making everything confident.

So the absolute offset has now survived **MSA (−0.11 Å), 5× sampling (≈0), and
templating (−0.93 to +0.11 Å)**. It is a property of rf3's PAE calibration on
this modality, not of our fold configuration. The practical consequence is
unchanged and now well supported: **the paper's absolute minPAE thresholds cannot
be transferred to rf3 and must be recalibrated empirically.** Its
calibration-free `ΔminPAE > 0` criterion transfers fine.

Templating is nonetheless worth adopting in `specs/specificity_block/`, on the
evidence that it raises ΔminPAE — the quantity the pipeline actually ranks on —
without costing discrimination. That is also what the paper does.

## openfold3 arm — worse than chance

40 of 64 folds (the $8.00 cap stopped it; the cut happened to fall after all five
specific TFs, so the argmin test is complete and only the non-binder rows are
missing, meaning no binder/non-binder gap can be computed).

| | argmin on own cognate site | ΔminPAE |
|---|---|---|
| openfold3 | **0/5** (0.62 expected by chance) | negative for all 5 |

openfold3 does emit a full per-token PAE (`pae` key), needs no extra flag, and
folds protein+DNA — it is mechanically usable. It is simply the weakest of the
three at this task.

Cost note worth keeping: openfold3's GPU-hours are **flat at ~0.137 h regardless
of complex size** (fixed ~2.3 GB checkpoint fetch dominates), so unlike protenix
it does not get cheaper for small complexes. $0.31/fold, i.e. ~14× rf3 and ~3×
protenix for the same panel.

## esmfold2 arm — July (pre-fix) and December revalidation (post-fix)

esmfold2 was originally excluded for emitting no PAE. A pecli patch
(`feat(esmfold2): opt-in per-token PAE output`, #175) added `--emit-pae`, which
writes `<id>_pae.npy` (float16, 0–32 Å) plus an `<id>_pae_tokens.json` sidecar, so
the exclusion was reopened on new evidence.

### July run (pre-side-chain-fix, 5 TFs × 5 targets = 25 folds)

| TF | on-target minPAE | ΔminPAE | argmin | in-motif |
|---|---|---|---|---|
| Zif268 | **0.71** | +2.92 | ✓ | yes |
| TBP | **1.13** | +0.51 | ✓ | yes |
| LambdaRep | **1.38** | +1.60 | ✓ | yes |
| Engrailed | 2.38 | +0.62 | ✓ | yes |
| MAX_bHLH | 5.09 | +1.62 | ✓ | yes |

**argmin 5/5**, but against only 4 off-targets per TF (a $6.00 cap dropped
`prnp`, `scramble` and `polygc`). **2 of 5 clear the paper's `minPAE < 1.25`
gate** (vs 1 of 5 on rf3).

**Warning:** these runs pre-date a 2026-09-18 model fix that corrected distorted
side chains in multi-chain complexes. The revalidation below supersedes them.

#### Caveats from the July run (still apply to the revalidation)

1. **Not apples-to-apples vs rf3.** The July run was scored against 4 off-targets
   while rf3/protenix/openfold3 were scored against 7. **Rescored on the matched
   5-target panel: esmfold2 5/5, rf3 4/5, protenix 3/5, openfold3 0/5.**
2. **One of the five hits rests on a per-target main effect.** After
   double-centring to strip per-TF and per-target main effects,
   **esmfold2 is 4/5** — LambdaRep's hit does not survive, because `lambda_OL1` is
   the globally easiest target in the panel.

#### July verification

Verdict **CONFIRMED**. The token mapping was triple-corroborated: token counts
against known composition; chains classified by CIF `label_comp_id` composition
rather than trusting input order; and the container's own `pair_chains_mean_pae`
reproduced from independently built masks to |diff| ≤ 5e-4. All 25 minPAE values
and all 5 summary rows reproduce bit-exactly from a from-scratch numpy/json path
that never imports the analysis code. Also checked: no positional fallback needed
(token_chain_ids non-null 25/25); not saturated (fraction ≥31 Å = 0.00018);
asymmetry intact (max |pae − paeᵀ| 13.8–22.9 Å per fold); no ties (smallest
margin TBP 0.51 Å).

### December revalidation (post-side-chain-fix, full 8×8 panel = 64 folds)

Re-ran the full panel (8 proteins × 8 DNA targets) on the fixed model to confirm
the July discrimination result. All 64 complexes submitted as **one batched
esmfold2 run** (run `1fdcaa`, group `oracle-controls-esmfold2-revalidation`).
Actual cost: **$0.17 for 64 complexes = $0.0027/complex** — the ~6-minute
model-weight restore is paid once per run, making batched esmfold2 cheaper per
complex than rf3.

| TF | on-target minPAE | ΔminPAE | argmin | on own site |
|---|---|---|---|---|
| Zif268 | **0.51** | +0.19 | zif268_site | yes |
| LambdaRep | **0.66** | +0.15 | lambda_OL1 | yes |
| MAX_bHLH | **1.58** | +0.45 | ebox | yes |
| Engrailed | **1.48** | +0.22 | hd_taatta | yes |
| TBP | **0.55** | +0.09 | tata | yes |

| class | representative | panel min minPAE |
|---|---|---|
| non-specific binder | Sac7d | 0.96 |
| non-binder | GFP | 7.26 |
| non-binder | Ubiquitin | 3.94 |

**argmin hit rate 5/5** (0.62 expected by chance), confirmed on the fixed model
with the full 8-target panel. TBP correct — esmfold2 remains the only oracle that
models this minor-groove reader.

**3 of 5 clear the paper's `minPAE < 1.25` gate** (Zif268 0.51, LambdaRep 0.66,
TBP 0.55). MAX_bHLH (1.58) and Engrailed (1.48) are close misses. A gate at ~1.6
would pass all five.

#### Effect of the side-chain fix

The fix shifted minPAE down systematically: 24 of 25 shared folds have lower
minPAE (mean shift −2.25 Å). MAX_bHLH saw the largest change (5.09 → 1.58),
consistent with the warning that distortion was worst in multi-chain complexes
(MAX_bHLH is a 4-chain dimer).

| TF | Jul on-tgt | Dec on-tgt | Jul Δ (5 tgt) | Dec Δ (5 tgt) | Dec Δ (8 tgt) |
|---|---|---|---|---|---|
| Zif268 | 0.71 | **0.51** | +2.92 | +2.11 | +0.19 |
| LambdaRep | 1.38 | **0.66** | +1.60 | +0.15 | +0.15 |
| MAX_bHLH | 5.09 | **1.58** | +1.62 | +0.45 | +0.45 |
| Engrailed | 2.38 | **1.48** | +0.62 | +0.22 | +0.22 |
| TBP | 1.13 | **0.55** | +0.51 | +0.09 | +0.09 |

ΔminPAE margins are thinner on the fixed model even on the same 5 targets: the
systematic downward shift compressed off-target values more than on-target ones.
The thinnest margins (TBP +0.09, LambdaRep +0.15) leave little headroom.
Discrimination (argmin 5/5) is preserved; the margins are real but tight.

#### Binder/non-binder separation on esmfold2

Now measurable for the first time (the July run had no non-binder/non-specific rows).

| oracle | binders (best minPAE) | non-binders (best minPAE) | gap |
|---|---|---|---|
| rf3 | 1.07 – 6.60 (excl. TBP) | 15.72 – 16.23 | **+9.12 Å** |
| esmfold2 | 0.51 – 1.58 (excl. TBP) | 3.94 – 7.26 | **+2.36 Å** |

Sac7d (non-specific binder) scores 0.96 on esmfold2 — below every specific TF's
on-target, the same confound protenix showed. The binder/non-binder gap is
positive but narrower than rf3's, because the systematic downward shift compresses
the whole scale.

Data: `results/oracle_controls/esmfold2_revalidation_{folds,summary}.csv`

## Four-oracle summary (updated December 2026)

| oracle | argmin, 8-target | argmin, 5-target | double-centred | binder/non-binder gap | $/fold (single) | $/fold (batched) |
|---|---|---|---|---|---|---|
| rf3 | **4/5** | 4/5 | **4/5** | **+9.12 Å** (excl. TBP) | $0.022 | — |
| protenix | 2/5 | 3/5 | 1/5 | −2.97 Å (overlap) | $0.042 | — |
| openfold3 | 0/5 | 0/5 | — | not measured (cap) | $0.31 | — |
| **esmfold2** (Jul, pre-fix) | — | **5/5** | **4/5** | not measured (scope) | $0.22 | — |
| **esmfold2** (Dec, post-fix) | **5/5** | — | — | +2.36 Å | $0.22 | **$0.0027** |

The December revalidation is now the definitive esmfold2 result: it uses the
fixed model (post-2026-09-18 side-chain correction), runs the full 8-target
panel, and includes the binder/non-binder classes the July run lacked.

**esmfold2 beats rf3 on discrimination** (5/5 vs 4/5 on the full panel) **and
on cost when batched** ($0.0027 vs $0.022/fold). rf3 retains a wider
binder/non-binder gap (+9.12 vs +2.36 Å) and wider ΔminPAE margins. esmfold2 has
better absolute calibration (3/5 vs 1/5 clearing the paper's 1.25 gate) and is
the only oracle that models TBP.

The ΔminPAE margins on esmfold2 are thin (TBP +0.09, LambdaRep +0.15), so the
ranking is correct but has less headroom than rf3. For noisy de novo designs the
tight margins are a real consideration — a design near the decision boundary could
flip. protenix and openfold3 remain behind on every column.

## Consequence for the pipeline

**Updated December 2026.** The earlier conclusion named rf3 as primary on cost.
The esmfold2 revalidation changes the balance:

- **Batched esmfold2 is cheaper than rf3** ($0.0027 vs $0.022/fold). The cost
  argument that originally favoured rf3 is reversed.
- **esmfold2 is 5/5 on the full panel** (rf3 4/5), and is the only oracle that
  models TBP.
- **3/5 TFs clear the paper's minPAE < 1.25 gate on esmfold2** (rf3 1/5), so
  the threshold-recalibration problem is substantially reduced.
- **ΔminPAE margins are thinner on esmfold2** (+0.09 to +0.45 vs rf3's +0.26
  to +1.93), so noisy designs have less headroom. This is the main trade-off.

The oracle decision for the specificity block — which oracle to use for the
production pipeline — now rests on how much the thin ΔminPAE margins matter for
real de novo designs. The ranking is better (5/5 vs 4/5), the calibration is
better (3/5 vs 1/5 at the paper's gate), and the cost is lower. The risk is that
a +0.09 margin on a natural TF may not survive the noise of a de novo design.

The PRNP column is included in both heatmaps, so the oracle's behaviour on this
project's actual design target is measured on the same footing as the natural
controls. No control protein has PRNP as its cognate site, so those cells are
off-target readings for every row — they are a baseline for what an
unoptimised protein scores against our target, not a positive result.
