"""
Configuración centralizada y curación documentada del caso de estudio:
Pseudomonas putida KT2440 (iJN1463) -> 4-hidroxibenzoato (4-HB).

Todas las restricciones aplicadas sobre el modelo base están separadas por
criterio bioquímico y computacional para garantizar trazabilidad metodológica.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, FrozenSet, List, Tuple

# Rutas del repositorio
ROOT = Path(__file__).resolve().parents[1]
DATA_RAW_DIR = ROOT / "data" / "raw"
DEFAULT_MODEL_PATH = DATA_RAW_DIR / "iJN1463.xml"
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"
REPORTS_DIR = ROOT / "reports"

# Parámetros globales de simulación (entrada isocarbonada en M9 aerobio)
SOLVER_NAME = "cplex"
RANDOM_SEED = 42
BOUND_LIMIT = 1000.0
C_UPTAKE = 30.0  # C-mmol gDW^-1 h^-1 (10.0 mmol glicerol | 5.0 mmol glucosa)

# Identificadores del sistema biológico en iJN1463
BIOMASS_RXN = "BIOMASS_KT2440_WT3"
PRODUCT_RXN = "EX_4hbz_e"
PRODUCT_CARBONS = 7
PATHWAY_RXN = "CHRPL"
PRECURSOR_MET = "pyr_c"

# Cepa base deficiente en catabolismo de 4-HB (4HBHYOX / pobA)
BASE_PROTECT_GENES: Tuple[str, ...] = ("PP_3537",)

# --- Restricciones de curación y contexto fisiológico (8 reacciones vinculantes) ---
# 1. Curación de red: reacciones huérfanas sin GPR en iJN1463 (atajos espurios hacia pyr_c)
CURATION_ORPHAN_RXNS: Tuple[str, ...] = ("CYSTL", "CYSDS")

# 2. Curación de promiscuidad enzimática: actividad secundaria OAA-descarboxilasa de Eda (PP_1024)
#    anotada sin límite cinético en iJN1463 (vinculante para D2_EDD_PYK; inactivada por GPR en D1)
CURATION_PROMISCUITY_RXNS: Tuple[str, ...] = ("OAADC",)

# 3. Contexto fisiológico en M9-glicerol aerobio: rutas catabólicas/fermentativas inactivas
CONDITION_INACTIVE_SHUNTS: Tuple[str, ...] = ("SERD_L", "MCITL2", "LDH_D", "LDH_D2")

# 4. Supuesto operativo en metabolismo central (principal riesgo de escape en ALE; candidato ΔmaeB)
CENTRAL_CARBON_ASSUMPTIONS: Tuple[str, ...] = ("ME2",)

# Conjunto consolidado aplicado en evaluaciones a nivel génico (Fases 3 y 4)
MODEL_CONTEXT_RXNS: Tuple[str, ...] = (
    CURATION_ORPHAN_RXNS
    + CURATION_PROMISCUITY_RXNS
    + CONDITION_INACTIVE_SHUNTS
    + CENTRAL_CARBON_ASSUMPTIONS
)

# Restricción auxiliar exclusiva del MILP en espacio de reacciones (gene_kos=False):
# AGPOP comparte exactamente la misma GPR que PYK (PP_1362 or PP_4301). No se aplica
# en la validación génica independiente ni en los análisis de Fase 4.
MILP_SHARED_GPR_RXNS: Tuple[str, ...] = ("AGPOP",)

# Metadatos trazables para tablas de justificación y documentación
CONTEXT_METADATA: List[Dict[str, str]] = [
    {
        "ID": "CYSTL",
        "Categoria": "Curación de red (sin GPR)",
        "Justificacion": "Cistationina beta-liasa sin soporte génico en iJN1463; atajo espurio de azufre hacia piruvato.",
    },
    {
        "ID": "CYSDS",
        "Categoria": "Curación de red (sin GPR)",
        "Justificacion": "Cisteína desulfhidrasa sin GPR en iJN1463; genera flujo artificial hacia piruvato.",
    },
    {
        "ID": "OAADC",
        "Categoria": "Curación de promiscuidad",
        "Justificacion": "Actividad secundaria descarboxilasa de OAA asignada a Eda (PP_1024) sin cota cinética.",
    },
    {
        "ID": "SERD_L",
        "Categoria": "Contexto M9-glicerol",
        "Justificacion": "L-serina deaminasa catabólica reprimida en medio mínimo sin aminoácidos exógenos.",
    },
    {
        "ID": "MCITL2",
        "Categoria": "Contexto M9-glicerol",
        "Justificacion": "Ciclo del 2-metilcitrato (catabolismo de propionato) inactivo en cultivo sobre glicerol.",
    },
    {
        "ID": "LDH_D",
        "Categoria": "Contexto M9-glicerol",
        "Justificacion": "D-lactato deshidrogenasa fermentativa inactiva en respiración aerobia estricta.",
    },
    {
        "ID": "LDH_D2",
        "Categoria": "Contexto M9-glicerol",
        "Justificacion": "Oxidación de D-lactato dependiente de quinona inactiva sin lactato exógeno.",
    },
    {
        "ID": "ME2",
        "Categoria": "Supuesto metabolismo central",
        "Justificacion": "Enzima málica NADP-dependiente (PP_5085, maeB); baja actividad en glicerol, vía potencial de escape en ALE.",
    },
]

# Secreciones inorgánicas estándar excluidas de la auditoría de subproductos orgánicos
DEFAULT_IGNORED_SECRETIONS: FrozenSet[str] = frozenset({"EX_co2_e", "EX_h2o_e", "EX_h_e"})


def ensure_output_dirs() -> Tuple[Path, Path]:
    """Crea (si no existen) y devuelve los directorios de tablas y figuras."""
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    return TABLES_DIR, FIGS_DIR


def rel_path(path: Path) -> str:
    """Devuelve una ruta relativa POSIX respecto a la raíz del repositorio."""
    return path.resolve().relative_to(ROOT).as_posix()