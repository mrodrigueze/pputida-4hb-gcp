from pathlib import Path
import cobra

# Ruta por defecto relativa a la raíz del repositorio
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MODEL_PATH = PROJECT_ROOT / "data" / "raw" / "iJN1463.xml"

# Medio mínimo M9 aeróbico estricto (22 componentes inorgánicos base de iJN1463).
# Cierra automáticamente los 9 xenobióticos/cetonas abiertos por defecto en BiGG.
M9_INORGANIC_BASE = {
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

SUBSTRATE_SPECS = {
    "glycerol": {"exchange": "EX_glyc_e", "carbons": 3, "mw": 92.09},
    "glucose": {"exchange": "EX_glc__D_e", "carbons": 6, "mw": 180.16},
}


def load_ijn1463(model_path=DEFAULT_MODEL_PATH, solver="cplex"):
    """Carga el modelo base iJN1463 (inmutable) y fija el solver indicado."""
    model = cobra.io.read_sbml_model(str(model_path))
    model.solver = solver
    return model


def set_m9_medium(model, substrate="glycerol", c_mmol_uptake=30.0, o2_uptake=100.0):
    """
    Aplica el medio M9 limpio,
    normalizado a una tasa fija de entrada de carbono (C-mmol/gDW/h).
    Si `substrate=None`, deja solo sales minerales (control sin fuente de carbono).
    """
    medium = M9_INORGANIC_BASE.copy()
    medium["EX_o2_e"] = float(o2_uptake)

    if substrate is not None:
        if substrate not in SUBSTRATE_SPECS:
            raise ValueError(f"Sustrato no soportado: {substrate}. Usa {list(SUBSTRATE_SPECS)}")
        spec = SUBSTRATE_SPECS[substrate]
        medium[spec["exchange"]] = float(c_mmol_uptake) / spec["carbons"]

    model.medium = medium
    return model