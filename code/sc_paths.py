"""Central path configuration for the single-cell pipeline.

Notebooks and figure scripts call ``load_paths()`` to obtain every base path. The active config file is chosen by
the ``SF3B1_PATHS`` environment variable:

* unset  -> ``code/conf/nb_paths.yaml``  (paths from the environment variables SF3B1_OUT, SF3B1_CNMF, SF3B1_DATA,
  SF3B1_GMT, which slurm/config.sh sets for the Slurm scripts)
* set    -> that YAML (absolute, or relative to the repo root or CWD)

``${VAR}`` / ``$VAR`` in a value is replaced by the environment variable; an unset variable is an error.

Usage in a notebook config cell / figure script::

    from sc_paths import load_paths
    P = load_paths()
    OUTPUT_ROOT = P.output_notebooks / "3_perturbation_effect_analysis"
    CNMF_DIR    = P.cnmf_base / "cnmf_module_analysis_d4d6d9" / "cnmf"
    PEGRNAS     = P.raw_root / "metadata" / "pegRNA_names.csv"
"""
import os
from pathlib import Path

import yaml

_CODE = Path(__file__).resolve().parent            # .../code
_REPO = _CODE.parent                               # repo root
_DEFAULT_CFG = _CODE / "conf" / "nb_paths.yaml"

_KEYS = ("output_notebooks", "cnmf_base", "raw_root", "gmt_dir", "panels_base")


class Paths:
    """Resolved pipeline base paths (all ``pathlib.Path``)."""

    __slots__ = _KEYS + ("config_file",)

    def __init__(self, d, config_file):
        missing = [k for k in _KEYS if k not in d]
        if missing:
            raise KeyError(f"{config_file}: missing path keys {missing}")
        for k in _KEYS:
            v = os.path.expandvars(str(d[k]))
            if "$" in v:
                raise KeyError(f"{config_file}: {k} = {d[k]!r} uses an unset environment variable "
                               "(source slurm/config.sh, or export it)")
            setattr(self, k, Path(v))
        self.config_file = Path(config_file)

    def as_dict(self):
        return {k: str(getattr(self, k)) for k in _KEYS}

    def __repr__(self):
        return "Paths(" + ", ".join(f"{k}={getattr(self, k)}" for k in _KEYS) + ")"


def config_path():
    """Path to the active YAML config (honours ``SF3B1_PATHS``)."""
    env = os.environ.get("SF3B1_PATHS")
    if not env:
        return _DEFAULT_CFG
    p = Path(env)
    if p.is_absolute():
        return p
    for base in (_REPO, Path.cwd()):               # relative -> repo root, then CWD
        cand = base / env
        if cand.exists():
            return cand
    return p


def load_paths():
    """Load the active path config and return a :class:`Paths`."""
    cfg = config_path()
    with open(cfg) as f:
        d = yaml.safe_load(f)
    return Paths(d, cfg)


if __name__ == "__main__":
    import sys as _sys
    # `python code/sc_paths.py --get output_notebooks` prints one path (for shell scripts).
    if len(_sys.argv) == 3 and _sys.argv[1] == "--get":
        key = _sys.argv[2]
        if key not in _KEYS:
            _sys.exit(f"unknown path key {key!r}; choose from {_KEYS}")
        print(getattr(load_paths(), key))
    else:
        # `python code/sc_paths.py` prints the active resolution (login-node safe).
        P = load_paths()
        print(f"config: {P.config_file}")
        for k in _KEYS:
            print(f"  {k:16s} = {getattr(P, k)}")
