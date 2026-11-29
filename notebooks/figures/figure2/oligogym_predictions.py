"""Test-split predictions of every OligoGym classical model, for Figure 2 panels a to c.

Each featurizer (k-mers, one-hot, thermodynamic) is crossed with each model (ridge, k-nearest
neighbors, random forest, XGBoost) and each target (the inhibition, and the inhibition minus the
mean of its experiment), on sequence and chemistry only. Every model is fitted on train+val of the
frozen split and predicts every held-out test row, so build_data.py can put it through the same
per-experiment scoring as the other methods.

Needs OligoGym, so run it in the OligoGym environment (notebooks/competitors/oligogym/README.md):

    python oligogym_predictions.py

Writes data/oligogym_predictions.parquet: index_oligo, one column per model named
`OligoGym·<featurizer>·<model>·<target>`, and for panels b and c one column per featurizer,
`OligoGym·<featurizer>`, holding XGBoost on the experiment-demeaned target.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OLIGOGYM = REPO / "notebooks" / "competitors" / "oligogym"
sys.path[:0] = [str(OLIGOGYM), str(REPO), str(REPO / "src")]

from helm_bridge import add_helm_column  # noqa: E402
from notebooks.models import common  # noqa: E402
from run_baselines import build_featurizers, build_models, featurize  # noqa: E402

from tauso.data.consts import ASO_SEQUENCE  # noqa: E402

FEATURIZERS = {"k-mers": "kmers", "one-hot": "onehot", "thermo": "thermo"}
MODELS = ("linear", "knn", "rf", "xgboost")
VARIANTS = ("reg", "clean_exp")
SEED = 1
SHORTLIST_MODEL, SHORTLIST_VARIANT = "xgboost", "clean_exp"


def column(featurizer, model, variant):
    return f"OligoGym·{featurizer}·{model}·{variant}"


def main():
    df, _ = common.load_dataset()
    df = add_helm_column(df)
    trainval, test = common.split(df)
    pad_length = int(df[ASO_SEQUENCE].str.len().max())

    predictions = pd.DataFrame({"index_oligo": test["index_oligo"].to_numpy()})
    featurizers = build_featurizers(FEATURIZERS.values())
    models = build_models(MODELS, SEED)
    for label, name in FEATURIZERS.items():
        x_trainval, x_test = featurize(featurizers[name], trainval, test, pad_length)
        for variant in VARIANTS:
            y = common._target(trainval, common.VARIANTS[variant])
            for model_name, make_model in models.items():
                key = column(label, model_name, variant)
                try:
                    model = make_model()
                    model.fit(x_trainval, y)
                    predictions[key] = np.asarray(model.predict(x_test), dtype=np.float64).ravel()
                except Exception as exc:
                    print(f"{key:44} FAILED: {type(exc).__name__}: {exc}", flush=True)
                    continue
                scores = common.metrics_from(predictions[key].to_numpy(), test)
                print(f"{key:44} exp_med {scores['exp_med']:.4f}  gxc_med {scores['gxc_med']:.4f}", flush=True)
        predictions[f"OligoGym·{label}"] = predictions[column(label, SHORTLIST_MODEL, SHORTLIST_VARIANT)]

    out = HERE / "data" / "oligogym_predictions.parquet"
    predictions.to_parquet(out, index=False)
    print(f"wrote {out} ({len(predictions):,} rows, {predictions.shape[1] - 1} columns)")


if __name__ == "__main__":
    main()
