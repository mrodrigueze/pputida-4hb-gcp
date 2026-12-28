"""
Módulo de carga inmutable, estandarización numérica y definición de medios mínimos
para modelos metabólicos a escala genómica (GEM) en COBRApy.

Convenciones:
    - El archivo SBML en disco nunca se modifica; toda restricción se aplica en memoria.
    - Los límites artificiales de flujo (±999999.0 en BiGG) se normalizan al estándar
      COBRApy/CPLEX (±1000.0) para garantizar estabilidad numérica en problemas MILP.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, Optional, Tuple

import cobra
from cobra.flux_analysis import pfba

# Silenciar mensajes informativos repetitivos al reasignar model.medium
logging.getLogger("cobra.medium.boundary_types").setLevel(logging.WARNING)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MODEL_PATH = PROJECT_ROOT / "data" / "raw" / "iJN1463.xml"

# Medio mineral mínimo M9 aerobio estricto (22 intercambios inorgánicos nativos de iJN1463,
# excluyendo los 9 compuestos orgánicos/xenobióticos abiertos por defecto en BiGG).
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

# Especificaciones moleculares de fuentes de carbono para comparaciones isocarbonadas
SUBSTRATE_SPECS: Dict[str, Dict[str, object]] = {
    "glycerol": {"exchange": "EX_glyc_e", "carbons": 3, "mw": 92.09},
    "glucose": {"exchange": "EX_glc__D_e", "carbons": 6, "mw": 180.16},
}


def normalize_reaction_bounds(model: cobra.Model, bound_limit: float = 1000.0) -> int:
    """Normaliza cotas artificiales (p. ej., ±999999.0) al intervalo [-bound_limit, bound_limit].

    Parameters
    ----------
    model : cobra.Model
        Modelo metabólico cargado en memoria.
    bound_limit : float, default=1000.0
        Cota absoluta máxima permitida para flujos no restringidos.

    Returns
    -------
    int
        Número total de cotas inferiores y superiores ajustadas.
    """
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
    solver: str = "cplex",
    normalize_bounds: bool = True,
    bound_limit: float = 1000.0,
) -> cobra.Model:
    """Carga un modelo SBML en modo solo lectura con solver y normalización opcional.

    Parameters
    ----------
    model_path : Path or str
        Ruta al archivo SBML (.xml).
    solver : str, default="cplex"
        Interfaz de solver compatible con optlang ('cplex', 'gurobi', 'glpk', 'scipy').
    normalize_bounds : bool, default=True
        Si True, acota límites artificiales a ±bound_limit.
    bound_limit : float, default=1000.0
        Límite de estandarización numérica.

    Returns
    -------
    cobra.Model
        Instancia del modelo lista para simulación.
    """
    model = cobra.io.read_sbml_model(str(model_path))
    model.solver = solver
    if normalize_bounds:
        normalize_reaction_bounds(model, bound_limit=bound_limit)
    return model


def load_ijn1463(solver: str = "cplex", normalize_bounds: bool = True) -> cobra.Model:
    """Atajo reproducible para cargar Pseudomonas putida KT2440 (iJN1463)."""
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
    """Configura un medio mínimo M9 estricto y una fuente de carbono isocarbonada.

    Parameters
    ----------
    model : cobra.Model
        Modelo objetivo sobre el que se aplica el medio.
    substrate : str or None, default="glycerol"
        Clave de SUBSTRATE_SPECS ('glycerol', 'glucose') o None para control sin carbono.
    c_mmol_uptake : float, default=30.0
        Tasa máxima de entrada de carbono en C-mmol gDW^-1 h^-1.
    o2_uptake : float, default=100.0
        Límite máximo de consumo de O2 en mmol gDW^-1 h^-1.
    base_medium : dict, optional
        Diccionario alternativo de intercambios inorgánicos (por defecto M9_INORGANIC_MEDIUM).

    Returns
    -------
    dict
        Diccionario final asignado a model.medium.
    """
    inorganic = dict(base_medium if base_medium is not None else M9_INORGANIC_MEDIUM)
    if "EX_o2_e" in inorganic:
        inorganic["EX_o2_e"] = float(o2_uptake)

    # Conservar únicamente reacciones de intercambio presentes en el modelo (portabilidad)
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
            raise KeyError(f"La reacción de intercambio '{ex_id}' no existe en el modelo {model.id}.")
        medium[ex_id] = float(c_mmol_uptake) / carbons

    model.medium = medium
    return medium


def test_energy_generating_cycles(
    model: cobra.Model,
    atpm_rxn_id: str = "ATPM",
) -> Tuple[Tuple[str, float], Tuple[str, float]]:
    """Evalúa ausencia de ciclos generadores de energía (EGCs; Fritzemeier et al., 2017).

    Comprueba el flujo máximo de mantenimiento energético (ATPM) bajo:
      - Prueba A: todos los intercambios cerrados y entrada por sinks bloqueada.
      - Prueba B: únicamente H2O y O2 disponibles sin fuente de carbono ni donadores orgánicos.
    """
    with model as m:
        m.medium = {}
        for rxn in m.sinks:
            rxn.lower_bound = 0.0

        atpm = m.reactions.get_by_id(atpm_rxn_id)
        atpm.bounds = (0.0, 1000.0)
        m.objective = atpm_rxn_id

        sol_closed = m.optimize()
        res_a = (sol_closed.status, float(sol_closed.objective_value or 0.0))

        open_inorg = {
            rid: 1000.0 for rid in ("EX_h2o_e", "EX_o2_e") if rid in m.reactions
        }
        m.medium = open_inorg
        sol_h2o_o2 = m.optimize()
        res_b = (sol_h2o_o2.status, float(sol_h2o_o2.objective_value or 0.0))

    return res_a, res_b


def evaluate_baseline_bounds_invariance(
    model_path: Path | str,
    biomass_rxn: str,
    product_rxn: str,
    medium_fn,
    solver: str = "cplex",
    bound_limit: float = 1000.0,
) -> Tuple[Dict[str, float], Dict[str, float], int]:
    """Compara el fenotipo Wild-Type antes y después de normalizar cotas artificiales."""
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