"""cjci-tps v1.0.0: Cell-type-resolved Joint Causal Inference & Target Prioritization."""
from .ld_covariance import (
    load_cell_background_stats,
    load_ld_lookup,
    build_block_sufficient_stats,
    exact_coloc_abf,
)
from .model import (
    P_THRESH_DEFAULT,
    Z_THRESH_DEFAULT,
    fit_cjci_conservative,
    fit_cjci_extended,
)
from .tps import (
    DEFAULT_WEIGHTS,
    zero_anchored_norm,
    compute_tps,
    run_weight_sensitivity,
)

__version__ = "1.0.0"
__all__ = [
    "__version__",
    "P_THRESH_DEFAULT",
    "Z_THRESH_DEFAULT",
    "DEFAULT_WEIGHTS",
    "load_cell_background_stats",
    "load_ld_lookup",
    "build_block_sufficient_stats",
    "exact_coloc_abf",
    "fit_cjci_conservative",
    "fit_cjci_extended",
    "zero_anchored_norm",
    "compute_tps",
    "run_weight_sensitivity",
]
