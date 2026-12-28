"""
Carga inmutable, normalización numérica y definición de medios mínimos
para modelos metabólicos a escala genómica (GEM) en COBRApy.

Convenciones:
    - El archivo SBML en disco nunca se modifica; toda restricción se aplica en memoria.
    - Las cotas artificiales (±999999.0 en BiGG) se normalizan al estándar
      COBRApy/CPLEX (±1000.0) para asegurar condicionamiento numérico en MILP.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Callable, Dict, Optional, Tuple

import cobra
from cobra.flux_analysis import pfba

from src.config import BOUND_LIMIT, DEFAULT_MODEL_PATH, SOLVER_NAME

logging.getLogger("cobra.medium.boundary_types").setLevel(logging.WARNING)

# Medio mineral mínimo M9 aerobio estricto (22 intercambios inorgánicos nativos de iJN1463,
# excluyendo los 9 intercambios orgánicos/xenobióticos abiertos por defecto en BiGG).
M9_INORGANIC_MEDIUM: Dict[str, float] = {
    "EX_ca2_e": 10.0,
    "EX_cl_e": 10.0,
    "EX_co2_e": 100.0,
    "EX_cobalt2_e": 10.0,
    "EX_cu2_e": 10.0,
    "EX_fe2_e": 10.0,
    "EX_h2o_e": 100.0,
    "EX_h_e": 100.0,
    "EX_hco3_e": 10.0,
    "EX_k_e": 10.0,
    "EX_mg2_e": 10.0,
    "EX_mn2_e": 10.0,
    "EX_mobd_e": 10.0,
    "EX_na1_e": 10.0,
    "EX_nh4_e": 30.0,
    "EX_ni2_e": 10.0,
    "EX_o2_e": 100.0,
    "EX_pi_e": 10.0,
    "EX_sel_e": 10.0,
    "EX_so4_e": 10.0,
    "EX_tungs_e": 10.0,
    "EX_zn2_e": 10.0,
}

# Especificaciones moleculares para comparaciones isocarbonadas
SUBSTRATE_SPECS: Dict[str, Dict[str, object]] = {
    "glycerol": {"exchange": "EX_glyc_e", "carbons": 3, "mw": 92.09},
    "glucose": {"exchange": "EX_glc__D_e", "carbons": 6, "mw": 180.16},
}


def normalize_reaction_bounds(model: cobra.Model, bound_limit: float = BOUND_LIMIT) -> int:
    """Acota límites artificiales (p. ej., ±999999.0) al intervalo [-bound_limit, bound_limit]."""
    adjusted = 0
    for rxn in model.reactions:
        if rxn.lower_bound < -bound_limit:
            rxn.lower_bound = -bound_limit
            adjusted += 1
        if rxn.upper_bound > bound_limit:
            rxn.upper_bound = bound_limit
            adjusted += 1
    return adjusted


def load_gem(
    model_path: Path | str = DEFAULT_MODEL_PATH,
    solver: str = SOLVER_NAME,
    normalize_bounds: bool = True,
    bound_limit: float = BOUND_LIMIT,
) -> cobra.Model:
    """Carga un modelo SBML en memoria con solver configurado y normalización opcional."""
    model = cobra.io.read_sbml_model(str(model_path))
    model.solver = solver
    if normalize_bounds:
        normalize_reaction_bounds(model, bound_limit=bound_limit)
    return model


def load_ijn1463(solver: str = SOLVER_NAME, normalize_bounds: bool = True) -> cobra.Model:
    """Carga reproducible de Pseudomonas putida KT2440 (iJN1463)."""
    return load_gem(
        model_path=DEFAULT_MODEL_PATH,
        solver=solver,
        normalize_bounds=normalize_bounds,
    )


def set_m9_medium(
    model: cobra.Model,
    substrate: Optional[str] = "glycerol",
    c_mmol_uptake: float = 30.0,
    o2_uptake: float = 100.0,
    base_medium: Optional[Dict[str, float]] = None,
) -> Dict[str, float]:
    """Configura medio mínimo M9 estricto y una fuente de carbono isocarbonada."""
    inorganic = dict(base_medium if base_medium is not None else M9_INORGANIC_MEDIUM)
    if "EX_o2_e" in inorganic:
        inorganic["EX_o2_e"] = float(o2_uptake)

    medium = {rxn_id: val for rxn_id, val in inorganic.items() if rxn_id in model.reactions}

    if substrate is not None:
        if substrate not in SUBSTRATE_SPECS:
            raise ValueError(
                f"Sustrato '{substrate}' no definido. Opciones válidas: {list(SUBSTRATE_SPECS)}"
            )
        spec = SUBSTRATE_SPECS[substrate]
        ex_id = str(spec["exchange"])
        carbons = int(spec["carbons"])
        if ex_id not in model.reactions:
            raise KeyError(f"Reacción de intercambio '{ex_id}' ausente en '{model.id}'.")
        medium[ex_id] = float(c_mmol_uptake) / carbons

    model.medium = medium
    return medium


def test_energy_generating_cycles(
    model: cobra.Model,
    atpm_rxn_id: str = "ATPM",
) -> Tuple[Tuple[str, float], Tuple[str, float]]:
    """Evalúa ausencia de ciclos generadores de energía (EGCs; Fritzemeier et al., 2017).

    Retorna los resultados (estado, ATPM_max) bajo:
      - Prueba A: sistema completamente cerrado (sin intercambios ni entrada por sinks).
      - Prueba B: solo H2O y O2 abiertos (descarta generación espuria vía respiración).
    """
    with model as m:
        m.medium = {}
        for rxn in m.sinks:
            rxn.lower_bound = 0.0

        atpm = m.reactions.get_by_id(atpm_rxn_id)
        atpm.bounds = (0.0, BOUND_LIMIT)
        m.objective = atpm_rxn_id

        sol_closed = m.optimize()
        res_a = (sol_closed.status, float(sol_closed.objective_value or 0.0))

        m.medium = {rid: BOUND_LIMIT for rid in ("EX_h2o_e", "EX_o2_e") if rid in m.reactions}
        sol_h2o_o2 = m.optimize()
        res_b = (sol_h2o_o2.status, float(sol_h2o_o2.objective_value or 0.0))

    return res_a, res_b


def evaluate_baseline_bounds_invariance(
    model_path: Path | str,
    biomass_rxn: str,
    product_rxn: str,
    medium_fn: Callable[[cobra.Model], object],
    solver: str = SOLVER_NAME,
    bound_limit: float = BOUND_LIMIT,
) -> Tuple[Dict[str, float], Dict[str, float], int]:
    """Verifica invarianza del fenotipo Wild-Type antes y después de normalizar cotas."""
    m = load_gem(model_path=model_path, solver=solver, normalize_bounds=False)
    medium_fn(m)
    m.objective = biomass_rxn

    def _measure(mdl: cobra.Model) -> Dict[str, float]:
        sol = pfba(mdl)
        mu = float(sol.fluxes[biomass_rxn])
        q_prod_wt = float(sol.fluxes[product_rxn])
        with mdl as m_tmp:
            m_tmp.objective = product_rxn
            max_prod = float(m_tmp.slim_optimize())
        return {"mu_max": mu, "prod_wt": q_prod_wt, "prod_max": max_prod}

    raw_metrics = _measure(m)
    n_adj = normalize_reaction_bounds(m, bound_limit=bound_limit)
    norm_metrics = _measure(m)
    return raw_metrics, norm_metrics, n_adj