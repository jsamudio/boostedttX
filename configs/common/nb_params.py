"""
Notebook parameters that can be set from outside (make_an_plots.py, run_notebook.py --set, or a shell)
without editing the notebook:

    from nb_params import param
    TARGET_ERA = param("TARGET_ERA", "2018")      # environment variable NB_TARGET_ERA, else "2018"

Interactive use: nothing set, so the defaults written in the notebook apply. The type follows the default
(or `kind`): bool from 1/0/true/false/yes/no/on/off, int, float, list from a comma-separated string, str;
the string "none" gives None.
"""
import os

PREFIX = "NB_"
_TRUE, _FALSE = {"1", "true", "yes", "on"}, {"0", "false", "no", "off"}


def param(name, default, kind=None):
    raw = os.environ.get(PREFIX + name)
    if raw is None:
        return default
    value = raw.strip()
    if value.lower() == "none":
        return None
    kind = kind or (type(default) if default is not None else str)
    if kind is bool:
        if value.lower() in _TRUE:
            return True
        if value.lower() in _FALSE:
            return False
        raise ValueError(f"{PREFIX}{name}={raw!r}: expected 1/0, true/false, yes/no or on/off")
    if kind in (list, tuple):
        return kind(v.strip() for v in value.split(",") if v.strip())
    return kind(value)
