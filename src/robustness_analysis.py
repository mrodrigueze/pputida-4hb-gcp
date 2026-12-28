"""
Módulo para análisis de robustez operativa (estrés energético ATPM, limitación de oxígeno
e irreversibilidad termodinámica) y redistribución interna de flujos y cofactores en GEMs.

Principios metodológicos:
    - Manejo seguro de estados infactibles o letales sin residuos numéricos.
    - Verificación FVA (processes=1) en cada punto operativo para confirmar acoplamiento (min/max).
    - Cálculo de rendimiento de carbono sobre el sustrato efectivamente consumido (crucial
      bajo limitación de O2 cuando q_sustrato cae por debajo del límite del medio).
    - Cuantificación exacta del recambio (turnover) de cofactores y precursores en estado estacionario.
"""

from __future__ import annotations

import warnings
from typing import Callable, Dict, FrozenSet, List, Optional, Sequence, Tuple

import cobra
import pandas as pd
from cobra.flux_analysis import flux_variability_analysis, pfba

from src.config import DEFAULT_IGNORED_SECRETIONS


def parse_gene_ids_from_label(genes_ko_str: str) -> List[str]:
    """Extrae identificadores gene.id desde cadenas tipo 'PP_1010(edd), PP_1362(pykA)'."""
    text = str(genes_ko_str).strip()
    if not text or text.lower() in {"ninguno", "none", "nan"}:
        return []
    return [item.split("(")[0].strip() for item in text.split(",") if item.strip()]


def _evaluate_operating_point(
    model: cobra.Model,
    biomass_rxn: str,
    product_rxn: str,
    substrate_ex_rxn: str,
    substrate_carbons: int,
    product_carbons: int,
    o2_ex_rxn: str = "EX_o2_e",
    co2_ex_rxn: str = "EX_co2_e",
    ignored_secretions: FrozenSet[str] = DEFAULT_IGNORED_SECRETIONS,
) -> Dict[str, object]:
    """Evalúa un punto operativo único (pFBA, FVA al 100% de mu_max y auditoría de subproductos)."""
    model.objective = biomass_rxn
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        sol_fba = model.optimize()

    if sol_fba.status != "optimal" or sol_fba.objective_value is None or sol_fba.objective_value < 1e-6:
        return {
            "Estado": "Infactible",
            "mu_max (h^-1)": 0.0,
            "q_sustrato": 0.0,
            "q_O2": 0.0,
            "q_CO2": 0.0,
            "prod_min_100%": 0.0,
            "prod_max_100%": 0.0,
            "C_yield (%)": 0.0,
            "Y_P/X (mmol/gDW)": 0.0,
            "Subproductos": "N/A",
        }

    try:
        sol = pfba(model)
    except Exception:
        sol = sol_fba

    mu = float(sol.fluxes[biomass_rxn])
    q_sub = abs(float(sol.fluxes[substrate_ex_rxn]))
    q_o2 = abs(float(sol.fluxes[o2_ex_rxn])) if o2_ex_rxn in model.reactions else 0.0
    q_co2 = float(sol.fluxes[co2_ex_rxn]) if co2_ex_rxn in model.reactions else 0.0

    try:
        fva = flux_variability_analysis(
            model, reaction_list=[product_rxn], fraction_of_optimum=1.0, processes=1
        )
    except Exception:
        fva = flux_variability_analysis(
            model, reaction_list=[product_rxn], fraction_of_optimum=0.99999, processes=1
        )

    q_min = max(0.0, float(fva.loc[product_rxn, "minimum"]))
    q_max = max(0.0, float(fva.loc[product_rxn, "maximum"]))
    c_in = q_sub * substrate_carbons

    ignore = set(ignored_secretions) | {product_rxn}
    byproducts = {
        r.id: round(float(sol.fluxes[r.id]), 4)
        for r in model.exchanges
        if sol.fluxes[r.id] > 1e-3 and r.id not in ignore
    }

    return {
        "Estado": "Viable",
        "mu_max (h^-1)": round(mu, 4),
        "q_sustrato": round(q_sub, 4),
        "q_O2": round(q_o2, 4),
        "q_CO2": round(q_co2, 4),
        "prod_min_100%": round(q_min, 4),
        "prod_max_100%": round(q_max, 4),
        "C_yield (%)": round((q_min * product_carbons / c_in) * 100.0, 2) if c_in > 1e-6 else 0.0,
        "Y_P/X (mmol/gDW)": round(q_min / mu, 3) if mu > 1e-6 else 0.0,
        "Subproductos": str(byproducts) if byproducts else "Ninguno",
    }


def sweep_atpm_stress(
    model: cobra.Model,
    atpm_values: Sequence[float],
    strains: Dict[str, Sequence[str]],
    biomass_rxn: str,
    product_rxn: str,
    substrate_ex_rxn: str,
    substrate_carbons: int,
    product_carbons: int,
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    atpm_rxn_id: str = "ATPM",
) -> pd.DataFrame:
    """Ejecuta un barrido de estrés de mantenimiento energético (ATPM) para múltiples cepas."""
    rows = []
    for strain_name, gene_ids in strains.items():
        with model as m:
            if context_fn is not None:
                context_fn(m)
            for gid in gene_ids:
                m.genes.get_by_id(gid).knock_out()

            atpm = m.reactions.get_by_id(atpm_rxn_id)
            orig_bounds = atpm.bounds
            for val in atpm_values:
                atpm.bounds = (float(val), max(float(val), orig_bounds[1]))
                metrics = _evaluate_operating_point(
                    m,
                    biomass_rxn=biomass_rxn,
                    product_rxn=product_rxn,
                    substrate_ex_rxn=substrate_ex_rxn,
                    substrate_carbons=substrate_carbons,
                    product_carbons=product_carbons,
                )
                rows.append({"Cepa": strain_name, "ATPM (mmol/gDW/h)": round(float(val), 2), **metrics})
            atpm.bounds = orig_bounds
    return pd.DataFrame(rows)


def sweep_oxygen_limitation(
    model: cobra.Model,
    o2_limits: Sequence[float],
    strains: Dict[str, Sequence[str]],
    biomass_rxn: str,
    product_rxn: str,
    substrate_ex_rxn: str,
    substrate_carbons: int,
    product_carbons: int,
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    o2_ex_rxn: str = "EX_o2_e",
) -> pd.DataFrame:
    """Ejecuta un barrido de limitación de oxígeno (EX_o2_e) para múltiples cepas."""
    rows = []
    for strain_name, gene_ids in strains.items():
        with model as m:
            if context_fn is not None:
                context_fn(m)
            for gid in gene_ids:
                m.genes.get_by_id(gid).knock_out()

            o2_rxn = m.reactions.get_by_id(o2_ex_rxn)
            orig_lb = o2_rxn.lower_bound
            for lim in o2_limits:
                o2_rxn.lower_bound = -float(lim)
                metrics = _evaluate_operating_point(
                    m,
                    biomass_rxn=biomass_rxn,
                    product_rxn=product_rxn,
                    substrate_ex_rxn=substrate_ex_rxn,
                    substrate_carbons=substrate_carbons,
                    product_carbons=product_carbons,
                    o2_ex_rxn=o2_ex_rxn,
                )
                rows.append({"Cepa": strain_name, "O2_max (mmol/gDW/h)": round(float(lim), 2), **metrics})
            o2_rxn.lower_bound = orig_lb
    return pd.DataFrame(rows)


def find_critical_atpm(
    model: cobra.Model,
    gene_ids: Sequence[str],
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    atpm_rxn_id: str = "ATPM",
) -> float:
    """Calcula el límite máximo estequiométrico de ATPM sostenible (donde mu -> 0)."""
    with model as m:
        if context_fn is not None:
            context_fn(m)
        for gid in gene_ids:
            m.genes.get_by_id(gid).knock_out()
        atpm = m.reactions.get_by_id(atpm_rxn_id)
        atpm.bounds = (0.0, 1000.0)
        m.objective = atpm_rxn_id
        return float(m.slim_optimize())


def compute_metabolite_turnover(
    model: cobra.Model,
    fluxes: pd.Series,
    met_ids: Sequence[str],
) -> Dict[str, float]:
    """Calcula el recambio total (síntesis neta = consumo neto) de cada metabolito en estado estacionario."""
    turnovers = {}
    for mid in met_ids:
        if mid not in model.metabolites:
            continue
        met = model.metabolites.get_by_id(mid)
        prod_sum = sum(
            max(0.0, rxn.metabolites[met] * float(fluxes[rxn.id]))
            for rxn in met.reactions
        )
        turnovers[mid] = round(prod_sum, 4)
    return turnovers


def metabolite_flux_breakdown(
    model: cobra.Model,
    fluxes: pd.Series,
    met_id: str,
    min_flux: float = 1e-3,
) -> pd.DataFrame:
    """Desglosa las reacciones productoras y consumidoras de un metabolito clave."""
    met = model.metabolites.get_by_id(met_id)
    rows = []
    for rxn in met.reactions:
        contrib = rxn.metabolites[met] * float(fluxes[rxn.id])
        if abs(contrib) >= min_flux:
            rows.append({
                "ID": rxn.id,
                "Rol": "Producción" if contrib > 0 else "Consumo",
                "Flujo_metabolito": round(abs(contrib), 4),
                "Flujo_reaccion": round(float(fluxes[rxn.id]), 4),
                "Nombre": rxn.name,
            })
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    totals = df.groupby("Rol")["Flujo_metabolito"].transform("sum")
    df["Porcentaje (%)"] = (df["Flujo_metabolito"] / totals * 100.0).round(2)
    return df.sort_values(["Rol", "Flujo_metabolito"], ascending=[False, False]).reset_index(drop=True)


def compare_flux_redistribution(
    model: cobra.Model,
    biomass_rxn: str,
    wt_genes: Sequence[str],
    mut_genes: Sequence[str],
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
    curated_rxn_groups: Optional[Dict[str, Sequence[str]]] = None,
    top_n_auto: int = 12,
) -> Tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Compara flujos pFBA y rangos FVA(100%) entre referencia y cepa diseñada."""
    with model as m_wt:
        if context_fn is not None:
            context_fn(m_wt)
        for gid in wt_genes:
            m_wt.genes.get_by_id(gid).knock_out()
        m_wt.objective = biomass_rxn
        flux_wt = pfba(m_wt).fluxes.copy()

    with model as m_mut:
        if context_fn is not None:
            context_fn(m_mut)
        for gid in mut_genes:
            m_mut.genes.get_by_id(gid).knock_out()
        m_mut.objective = biomass_rxn
        flux_mut = pfba(m_mut).fluxes.copy()

    rxn_to_group: Dict[str, str] = {}
    selected: List[str] = []
    if curated_rxn_groups:
        for grp, rids in curated_rxn_groups.items():
            for rid in rids:
                if rid in model.reactions and rid not in rxn_to_group:
                    rxn_to_group[rid] = grp
                    selected.append(rid)

    deltas = (flux_mut - flux_wt).abs().sort_values(ascending=False)
    added = 0
    for rid, dval in deltas.items():
        if added >= top_n_auto or dval < 0.2:
            break
        r = model.reactions.get_by_id(rid)
        if rid not in rxn_to_group and not r.boundary and r.compartments == {"c"} and r.gene_reaction_rule:
            rxn_to_group[rid] = "Otros cambios centrales"
            selected.append(rid)
            added += 1

    with model as m_wt:
        if context_fn is not None:
            context_fn(m_wt)
        for gid in wt_genes:
            m_wt.genes.get_by_id(gid).knock_out()
        m_wt.objective = biomass_rxn
        fva_wt = flux_variability_analysis(
            m_wt, reaction_list=selected, fraction_of_optimum=1.0, processes=1
        )

    with model as m_mut:
        if context_fn is not None:
            context_fn(m_mut)
        for gid in mut_genes:
            m_mut.genes.get_by_id(gid).knock_out()
        m_mut.objective = biomass_rxn
        fva_mut = flux_variability_analysis(
            m_mut, reaction_list=selected, fraction_of_optimum=1.0, processes=1
        )

    rows = []
    for rid in selected:
        r = model.reactions.get_by_id(rid)
        v_wt = float(flux_wt[rid])
        v_mut = float(flux_mut[rid])
        rows.append({
            "Via": rxn_to_group[rid],
            "ID": rid,
            "Nombre": r.name,
            "pFBA_WT": round(v_wt, 4),
            "pFBA_Mut": round(v_mut, 4),
            "Delta_flujo": round(v_mut - v_wt, 4),
            "Abs_Delta": round(abs(v_mut - v_wt), 4),
            "FVA_WT_100%": f"[{fva_wt.loc[rid, 'minimum']:.3f}, {fva_wt.loc[rid, 'maximum']:.3f}]",
            "FVA_Mut_100%": f"[{fva_mut.loc[rid, 'minimum']:.3f}, {fva_mut.loc[rid, 'maximum']:.3f}]",
        })

    return pd.DataFrame(rows), flux_wt, flux_mut


def evaluate_irreversibility_sensitivity(
    model: cobra.Model,
    biomass_rxn: str,
    product_rxn: str,
    substrate_ex_rxn: str,
    substrate_carbons: int,
    product_carbons: int,
    gene_ids: Sequence[str],
    rxn_id: str = "AKGDa",
    audit_met_id: str = "akg_c",
    context_fn: Optional[Callable[[cobra.Model], cobra.Model]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Evalúa sensibilidad fenotípica y redistribución en un nodo clave al imponer irreversibilidad (lb = 0)."""
    rows = []
    df_met_irrev = pd.DataFrame()

    for label, force_irrev in [
        (f"Nativo ({rxn_id} reversible)", False),
        (f"Restringido ({rxn_id} >= 0)", True),
    ]:
        with model as m:
            if context_fn is not None:
                context_fn(m)
            for gid in gene_ids:
                m.genes.get_by_id(gid).knock_out()
            if force_irrev:
                m.reactions.get_by_id(rxn_id).lower_bound = 0.0

            metrics = _evaluate_operating_point(
                m,
                biomass_rxn=biomass_rxn,
                product_rxn=product_rxn,
                substrate_ex_rxn=substrate_ex_rxn,
                substrate_carbons=substrate_carbons,
                product_carbons=product_carbons,
            )
            m.objective = biomass_rxn
            sol = pfba(m)
            rows.append({
                "Condicion": label,
                rxn_id: round(float(sol.fluxes[rxn_id]), 4),
                "PDH": round(float(sol.fluxes["PDH"]), 4) if "PDH" in m.reactions else 0.0,
                "CS": round(float(sol.fluxes["CS"]), 4) if "CS" in m.reactions else 0.0,
                **metrics,
            })
            if force_irrev:
                df_met_irrev = metabolite_flux_breakdown(m, sol.fluxes, audit_met_id)

    return pd.DataFrame(rows), df_met_irrev
