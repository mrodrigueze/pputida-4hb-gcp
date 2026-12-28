"""
Pipeline agnóstico al organismo para auditoría de nodos, poda bioquímica de candidatos,
traducción GPR y validación independiente de diseños acoplados al crecimiento (GCP).

Principios metodológicos implementados:
    1. Auditoría estructural previa del nodo producto y del precursor acoplado (GPR y esencialidad).
    2. Separación estricta entre contexto fisiológico / chasis base y búsqueda MILP de novo.
    3. Poda de blancos enzimáticos por tamaño molecular (1 <= C <= 12) autocontenida en SBML,
       excluyendo cofactores universales del conteo de carbonos (p. ej., acil-CoA con 21+ C),
       transporte, lípidos/ACP, tRNA y macromoléculas (criterio análogo a Feist et al., 2010).
    4. Optimización en espacio de reacciones y traducción determinista a genes mínimos vía AST.
    5. Verificación independiente en COBRApy (pFBA, FVA, pleiotropía y auditoría de subproductos).
"""

from __future__ import annotations

import ast
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import cobra
import numpy as np
import pandas as pd
from cobra.flux_analysis import (
    find_essential_genes,
    find_essential_reactions,
    flux_variability_analysis,
    pfba,
)

# Identificadores base (sin sufijo de compartimento) de cofactores y metabolitos inorgánicos
# excluidos del conteo de átomos de carbono al filtrar enzimas de carbono pequeño.
# Incluir coa/accoa/succoa/malcoa evita descartar reacciones centrales (p. ej. CS, PDH) por los 21 C del CoA.
CURRENCY_BASE_IDS: Set[str] = {
    "atp", "adp", "amp", "gtp", "gdp", "gmp",
    "ctp", "cdp", "cmp", "utp", "udp", "ump",
    "nad", "nadh", "nadp", "nadph", "fad", "fadh2",
    "coa", "accoa", "succoa", "malcoa",
    "thf", "10fthf", "5mthf", "mlthf", "methf",
    "amet", "ahcys", "q8", "q8h2", "mqn8", "mql8",
    "h", "h2o", "pi", "ppi", "nh4", "o2", "co2", "hco3", "so4",
}

DEFAULT_IGNORED_SECRETIONS: Set[str] = {"EX_co2_e", "EX_h2o_e", "EX_h_e"}


def audit_metabolite_node(
    model: cobra.Model,
    met_ids: Sequence[str],
    run_fva: bool = True,
) -> pd.DataFrame:
    """Audita estequiometría, balance de masa/carga, GPR y rango FVA de un nodo metabólico."""
    rxns = sorted(
        {
            r
            for mid in met_ids
            if mid in model.metabolites
            for r in model.metabolites.get_by_id(mid).reactions
        },
        key=lambda x: x.id,
    )
    fva_df = (
        flux_variability_analysis(model, reaction_list=[r.id for r in rxns], fraction_of_optimum=0.0)
        if run_fva and rxns
        else None
    )

    rows = []
    for r in rxns:
        balance = {} if r.boundary else r.check_mass_balance()
        row = {
            "ID": r.id,
            "Reaccion": r.build_reaction_string(),
            "Limites": f"[{r.lower_bound:.1f}, {r.upper_bound:.1f}]",
            "GPR": r.gene_reaction_rule,
            "Balance_OK": (len(balance) == 0) if not r.boundary else True,
        }
        if fva_df is not None:
            row["FVA_min"] = round(float(fva_df.loc[r.id, "minimum"]), 4)
            row["FVA_max"] = round(float(fva_df.loc[r.id, "maximum"]), 4)
        rows.append(row)
    return pd.DataFrame(rows)


def audit_precursor_producers(
    model: cobra.Model,
    precursor_met_id: str,
    exclude_rxns: Iterable[str] = (),
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Clasifica reacciones productoras de un precursor clave según esencialidad, GPR y flujo máximo."""
    ess_rxns = {r.id for r in find_essential_reactions(model)}
    ess_genes = {g.id for g in find_essential_genes(model)}
    met = model.metabolites.get_by_id(precursor_met_id)
    excluded = set(exclude_rxns)

    producers = [
        (r, "forward" if r.metabolites[met] > 0 else "reverse")
        for r in met.reactions
        if (r.metabolites[met] > 0 and r.upper_bound > 0)
        or (r.metabolites[met] < 0 and r.lower_bound < 0)
    ]
    fva = flux_variability_analysis(
        model, reaction_list=[r.id for r, _ in producers], fraction_of_optimum=0.0
    )

    rows = []
    for r, direction in producers:
        max_prod = float(fva.loc[r.id, "maximum"] if direction == "forward" else -fva.loc[r.id, "minimum"])
        is_essential = (r.id in ess_rxns) or any(g.id in ess_genes for g in r.genes)
        rows.append({
            "ID": r.id,
            "Sentido": direction,
            "Esencial": is_essential,
            "Tiene_GPR": bool(r.gene_reaction_rule),
            f"Max_{precursor_met_id}": round(max_prod, 4),
            "GPR": r.gene_reaction_rule,
        })

    df_all = pd.DataFrame(rows).sort_values(
        ["Esencial", "Tiene_GPR", f"Max_{precursor_met_id}"],
        ascending=[True, True, False],
    )
    df_active = df_all[
        (~df_all["Esencial"])
        & (~df_all["ID"].isin(excluded))
        & (df_all[f"Max_{precursor_met_id}"] > 1e-6)
    ].reset_index(drop=True)

    summary = {
        "total_productoras": len(df_all),
        "esenciales": int(df_all["Esencial"].sum()),
        "no_esenciales_activas": len(df_active),
        "sin_gpr_activas": int((~df_active["Tiene_GPR"]).sum()),
    }
    return df_active, summary


def apply_physiological_context(
    model: cobra.Model,
    inactive_rxn_ids: Sequence[str],
    precursor_met_id: Optional[str] = None,
) -> cobra.Model:
    """Restringe en memoria reacciones secundarias inactivas en el medio de cultivo.

    Si se indica precursor_met_id, bloquea únicamente la dirección productora de dicho metabolito
    preservando su sentido anabólico inverso en caso de reversibilidad.
    """
    met = model.metabolites.get_by_id(precursor_met_id) if precursor_met_id else None
    for rid in inactive_rxn_ids:
        if rid not in model.reactions:
            continue
        r = model.reactions.get_by_id(rid)
        if met is not None and met in r.metabolites and r.metabolites[met] < 0:
            r.lower_bound = 0.0
        else:
            r.upper_bound = 0.0
    return model


def apply_base_chassis(
    model: cobra.Model,
    inactive_rxn_ids: Sequence[str],
    protect_gene_ids: Sequence[str] = (),
    precursor_met_id: Optional[str] = None,
) -> cobra.Model:
    """Construye el chasis base productor en memoria (contexto fisiológico + bloqueo de degradación)."""
    apply_physiological_context(model, inactive_rxn_ids, precursor_met_id=precursor_met_id)
    for gid in protect_gene_ids:
        model.genes.get_by_id(gid).knock_out()
    return model


def is_small_carbon_enzyme(
    rxn: cobra.Reaction,
    max_carbons: int = 12,
    compartment: str = "c",
    currency_base_ids: Set[str] = CURRENCY_BASE_IDS,
) -> bool:
    """Determina si una reacción es una enzima intracelular de moléculas orgánicas pequeñas."""
    if not rxn.gene_reaction_rule or rxn.compartments != {compartment}:
        return False
    if "BIOMASS" in rxn.id.upper() or rxn.boundary:
        return False

    non_currency = [
        m for m in rxn.metabolites
        if m.id.rsplit("_", 1)[0] not in currency_base_ids
    ]
    if not non_currency:
        return False

    c_counts = [m.elements.get("C", 0) for m in non_currency]
    if max(c_counts) == 0 or max(c_counts) > max_carbons:
        return False
    if any("ACP" in m.id or "trna" in m.id.lower() for m in non_currency):
        return False
    return True


def build_reaction_ko_candidates(
    model: cobra.Model,
    max_carbons: int = 12,
    compartment: str = "c",
    exclude_rxns: Iterable[str] = (),
) -> Dict[str, float]:
    """Construye el diccionario ko_cost para StrainDesign con poda bioquímica sin sesgo de ruta."""
    excluded = set(exclude_rxns)
    return {
        r.id: 1.0
        for r in model.reactions
        if r.id not in excluded
        and is_small_carbon_enzyme(r, max_carbons=max_carbons, compartment=compartment)
    }


def minimal_gene_kos_from_gpr(gpr_str: str) -> Set[str]:
    """Traduce una regla booleana GPR al conjunto mínimo de gene.id que inactiva la reacción."""
    expr = gpr_str.strip()
    if not expr:
        return set()
    tree = ast.parse(expr, mode="eval").body

    def _eval(node: ast.AST) -> Set[str]:
        if isinstance(node, ast.Name):
            return {node.id}
        if isinstance(node, ast.BoolOp):
            if isinstance(node.op, ast.Or):
                # Isoenzimas (A or B): requiere eliminar todas las ramas
                combined: Set[str] = set()
                for child in node.values:
                    combined |= _eval(child)
                return combined
            if isinstance(node.op, ast.And):
                # Complejo enzimático (A and B): basta el subconjunto mínimo
                options = [_eval(child) for child in node.values]
                return min(options, key=lambda s: (len(s), sorted(s)))
        raise ValueError(f"Expresión GPR no soportada: '{gpr_str}'")

    return _eval(tree)


def inspect_gene_pleiotropy(model: cobra.Model, gene_ids: Sequence[str]) -> List[str]:
    """Devuelve todas las reacciones nativas inactivadas por un conjunto de deleciones génicas."""
    originally_active = {r.id for r in model.reactions if r.bounds != (0.0, 0.0)}
    with model as m_tmp:
        for gid in gene_ids:
            m_tmp.genes.get_by_id(gid).knock_out()
        return sorted(
            r.id for r in m_tmp.reactions
            if r.bounds == (0.0, 0.0) and r.id in originally_active
        )


def evaluate_strain_phenotype(
    model: cobra.Model,
    biomass_rxn: str,
    product_rxn: str,
    product_carbons: int,
    c_mmol_uptake: float,
    gene_ids: Sequence[str] = (),
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    pathway_rxn: Optional[str] = None,
    fva_fractions: Tuple[float, float] = (1.0, 0.8),
    ignored_secretions: Set[str] = DEFAULT_IGNORED_SECRETIONS,
) -> Dict[str, object]:
    """Verificación independiente en COBRApy (pFBA, FVA multi-nivel y auditoría de subproductos)."""
    f_hi, f_lo = fva_fractions
    hi_lbl = f"{int(round(f_hi * 100))}%"
    lo_lbl = f"{int(round(f_lo * 100))}%"

    with model as m:
        if context_fn is not None:
            context_fn(m)
        for gid in gene_ids:
            m.genes.get_by_id(gid).knock_out()

        m.objective = biomass_rxn
        sol_fba = m.optimize()
        if sol_fba.status != "optimal" or sol_fba.objective_value < 1e-6:
            res: Dict[str, object] = {
                "Estado": "Letal / Infactible",
                "mu_max (h^-1)": 0.0,
                f"prod_min_{hi_lbl}": 0.0,
                f"prod_max_{hi_lbl}": 0.0,
                f"prod_min_{lo_lbl}": 0.0,
                "C_yield (%)": 0.0,
                "Y_P/X (mmol/gDW)": 0.0,
                "Subproductos": "N/A",
            }
            if pathway_rxn:
                res[pathway_rxn] = 0.0
            return res

        sol = pfba(m)
        mu = float(sol.fluxes[biomass_rxn])
        fva_hi = flux_variability_analysis(m, reaction_list=[product_rxn], fraction_of_optimum=f_hi)
        fva_lo = flux_variability_analysis(m, reaction_list=[product_rxn], fraction_of_optimum=f_lo)

        q_min_hi = max(0.0, float(fva_hi.loc[product_rxn, "minimum"]))
        q_max_hi = max(0.0, float(fva_hi.loc[product_rxn, "maximum"]))
        q_min_lo = max(0.0, float(fva_lo.loc[product_rxn, "minimum"]))

        ignore = set(ignored_secretions) | {product_rxn}
        byproducts = {
            r.id: round(float(sol.fluxes[r.id]), 4)
            for r in m.exchanges
            if sol.fluxes[r.id] > 1e-3 and r.id not in ignore
        }

        res = {
            "Estado": "Viable",
            "mu_max (h^-1)": round(mu, 4),
            f"prod_min_{hi_lbl}": round(q_min_hi, 4),
            f"prod_max_{hi_lbl}": round(q_max_hi, 4),
            f"prod_min_{lo_lbl}": round(q_min_lo, 4),
            "C_yield (%)": round(q_min_hi * product_carbons / c_mmol_uptake * 100.0, 2),
            "Y_P/X (mmol/gDW)": round(q_min_hi / mu, 3) if mu > 1e-6 else 0.0,
            "Subproductos": str(byproducts) if byproducts else "Ninguno",
        }
        if pathway_rxn:
            res[pathway_rxn] = round(float(sol.fluxes[pathway_rxn]), 4)
        return res


def compute_production_envelope(
    model: cobra.Model,
    biomass_rxn: str,
    product_rxn: str,
    gene_ids: Sequence[str] = (),
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    n_low: int = 13,
    n_high: int = 15,
) -> pd.DataFrame:
    """Calcula la envolvente de producción (mu vs producto min/max) con malla refinada cerca de mu_max."""
    with model as m:
        if context_fn is not None:
            context_fn(m)
        for gid in gene_ids:
            m.genes.get_by_id(gid).knock_out()

        m.objective = biomass_rxn
        sol = m.optimize()
        if sol.status != "optimal" or sol.objective_value < 1e-6:
            return pd.DataFrame(columns=["mu", "flux_min", "flux_max"])

        mu_max = float(sol.objective_value)
        grid = np.unique(
            np.concatenate([
                np.linspace(0.0, 0.80 * mu_max, n_low),
                np.linspace(0.80 * mu_max, mu_max * (1.0 - 1e-6), n_high),
            ])
        )

        bio = m.reactions.get_by_id(biomass_rxn)
        orig_bounds = bio.bounds
        points = []
        for mu_val in grid:
            bio.bounds = (float(mu_val), float(mu_val))
            m.objective = product_rxn
            m.objective_direction = "min"
            s_min = m.optimize()
            m.objective_direction = "max"
            s_max = m.optimize()
            if s_min.status == "optimal" and s_max.status == "optimal":
                points.append({
                    "mu": float(mu_val),
                    "flux_min": max(0.0, float(s_min.objective_value)),
                    "flux_max": max(0.0, float(s_max.objective_value)),
                })
        bio.bounds = orig_bounds
        return pd.DataFrame(points)