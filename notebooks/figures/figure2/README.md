# Figure 2 — TAUSO against the published tools

One script per panel. Each reads only what is in `data/`, computes its own numbers and writes its
own PNG, so a panel can be read, rerun and reviewed on its own.

```
build_data.py                    assembles data/ from the deployed model and the feature store
data/scores.parquet              the comparison subset: labels + every method's score
data/non_standard_scores.parquet the held-out ASOs outside that subset that OligoAI also scored: other modified-sugar gapmer designs and DNA
data/screening_effort.csv        per experiment, the random-screening fold each method saves
data/oligogym_predictions.parquet  every OligoGym model (featurizer x model x target), predicting the test split
oligogym_predictions.py          fits those models (needs the OligoGym environment)
panel_a_ranking.py               ranking inside one experiment and across a gene x cell-line cohort; also writes the appendix table
panel_b_shortlist.py             what each method's top 5% actually delivers
panel_c_pick_placement.py        where each method's top-5% picks fall among the measured ASOs of their experiment
panel_d_by_design.py             the within-experiment ranking by gapmer design: standard gapmers, other modified-sugar designs, DNA
screening_effort.py              wet-lab work saved against a random screen (not drawn in the figure)
assemble.py                      the four panels on one canvas -> out/figure2.png
out/                             rendered panels and out/appendix_ranking.{csv,md}, every method's numbers (not tracked)
```

## Redrawing

```bash
tauso setup-features --include-competition     # once: the competitor scores
python oligogym_predictions.py                # only if OligoGym's predictions change; run in the OligoGym environment
python build_data.py                           # refresh data/ from the current model
python assemble.py                             # the whole figure
python panel_a_ranking.py                      # or any one panel
```

`build_data.py` is the only step that touches the model, the feature store or the training data.
Everything the panels draw is in `data/`, which is tracked: redrawing from a different model shows
up as a change to those files rather than silently under the plotting code.

## The comparison subset

Held-out test split, restricted to the two canonical gapmer architectures (5-10-5 2'-MOE and
3-10-3 cEt) that OligoAI scored: 21,041 ASOs over 274 experiments and 30 gene x cell-line cohorts.
Every other tool scored all of them.

A competitor score stored the other way round — larger meaning less knockdown — is flipped by
`build_data.py`, and only when it is anti-correlated in both groupings, which separates a reversed
convention from a tool that simply ranks badly in one of them. `OligoWalk·Tm` and `miRanda` are
flipped on the current data.

## Other designs

`data/non_standard_scores.parquet` holds the held-out ASOs the comparison subset leaves out, scored by TAUSO
and OligoAI (the other tools were not run on them), in two groups. `other` has modified sugar next to DNA but
not one of the two canonical architectures: 452 ASOs in 19 experiments, 18 of them with the 3 ASOs a Spearman
needs. `dna` has no modified sugar: 189 ASOs in 4 experiments, 3 of them with at least 5 ASOs, the smallest
experiment panel d draws for DNA because a Spearman over 3 ASOs can only be ±1 or ±0.5. Panel d draws the two
canonical architectures separately, from the comparison subset itself.

## OligoGym

The three OligoGym rows in panel a are its best model per featurizer (k-mers, one-hot, thermodynamic),
each XGBoost on the `clean_exp` target with sequence and chemistry only, picked from the grid in
`notebooks/competitors/oligogym/results/comparison.txt`. `oligogym_predictions.py` fits them on train+val
of the frozen split and writes their test predictions, which `build_data.py` scores like every other
method. The comparison table scores all 21,682 test rows; this figure scores the subset above, so
the numbers differ slightly (k-mers 0.345 there, 0.36 here).

## Panel a: the collapsed row

A published tool whose median is below 0.2 both inside an experiment and across a cohort is not drawn on its
own (`COLLAPSE_BELOW` in `panel_a_ranking.py`). Nine tools fall under it (OligoWalk x4, miRanda x2, sfold,
PFRED x2), shown as one row spanning their lowest to highest median. Each is in `out/appendix_ranking.md`
with its 95% CI and the number of experiments and cohorts it covers, which differs by tool because a tool
without a score for an ASO is skipped for that experiment.
