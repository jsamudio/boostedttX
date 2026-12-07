"""
k-fold SPANet models (Run 2 and Run 3): fold of an event = event number % n_folds.

The model of fold k is trained on the events of the other folds (parquet_to_h5.py --fold k, see
spanet_training.N_FOLDS) and applied only to the events of fold k. No event is scored by a model
that saw it in the training, and the full MC stays in the templates. n_folds = 2 is the even/odd
split: fold 0 (even events) is scored by the model trained on the odd events, and vice versa.
Data are treated the same way (event number % n_folds).

A model entry in spanet_models.py names its fold files with "{fold}" in "path" and gives "n_folds":
    "path": ".../run2_fold{fold}.onnx", "n_folds": 2
An entry without "n_folds" is a single model applied to all events, as before.
"""
import numpy as np


def fold_paths(name, info):
    """ONNX file of each fold of a model entry (one file without n_folds)."""
    n = int(info.get("n_folds", 1))
    if n < 1:
        raise ValueError(f"SPANet model {name}: n_folds = {n}, must be >= 1")
    if n == 1:
        if "{fold}" in info["path"]:
            raise ValueError(f"SPANet model {name}: '{{fold}}' in the path but no n_folds")
        return [info["path"]]
    if "{fold}" not in info["path"]:
        raise ValueError(f"SPANet model {name}: n_folds = {n} needs '{{fold}}' in the path")
    return [info["path"].format(fold=k) for k in range(n)]


def check_models(models):
    """Configuration-time check of the model entries {name: info} (raises ValueError)."""
    for name, info in models.items():
        fold_paths(name, info)


def run_folded(session, name, info, outputs, inputs, event_numbers):
    """Outputs of a model entry for all events: with n_folds > 1, the model of fold k on the events
    with event % n_folds == k. session(path) returns an onnxruntime session; inputs are arrays
    with the events along the first axis."""
    paths = fold_paths(name, info)
    if len(paths) == 1:
        return session(paths[0]).run(outputs, inputs)
    n = len(event_numbers)
    fold = np.asarray(event_numbers).astype(np.int64) % len(paths)
    result = None
    for k, path in enumerate(paths):
        sel = np.flatnonzero(fold == k)
        if len(sel) == 0:
            continue
        part = session(path).run(outputs, {key: value[sel] for key, value in inputs.items()})
        if result is None:
            result = [np.zeros((n,) + p.shape[1:], dtype=p.dtype) for p in part]
        for out, p in zip(result, part):
            out[sel] = p
    if result is None:              # no events in the chunk
        result = session(paths[0]).run(outputs, inputs)
    return result
