# Diseño *in silico* y análisis de robustez de cepas de *Pseudomonas putida* KT2440 acopladas al crecimiento para la producción de 4-hidroxibenzoato en glicerol (`iJN1463`)

Flujo reproducible de ingeniería metabólica basada en restricciones (*constraint-based modeling*) sobre el modelo metabólico a escala genómica **`iJN1463`** de *Pseudomonas putida* KT2440 (Nogales et al., 2020). El proyecto identifica, valida y audita estrategias de deleción génica orientadas a establecer **acoplamiento débil al crecimiento** (*weak growth-coupled production*, `wGCP`) para la exportación de **4-hidroxibenzoato (4-HB)** en medio mínimo M9 aerobio con **glicerol** (`30.0 C-mmol gDW^-1 h^-1`), empleando glucosa como referencia estequiométrica isocarbonada.

---

## Resumen de resultados (M9-glicerol, `30.0 C-mmol gDW^-1 h^-1`)

| Fase | Alcance | Métricas verificadas |
| :--- | :--- | :--- |
| **1. Auditoría** | Calidad (`MEMOTE`), EGCs y estabilidad numérica | `2,927` reacciones, `2,153` metabolitos, `1,462` genes; MEMOTE `76%` global; `0` ciclos generadores de energía ($\text{ATPM}_{\max} = 0.0$); `3,546` cotas normalizadas a `±1000.0` ($\lvert\Delta\rvert < 10^{-14}$); `9` intercambios orgánicos residuales de BiGG excluidos. |
| **2. Línea base** | *Wild-Type* (`pFBA`, `FVA`, envolventes) | Glicerol vs. glucosa isocarbonada: $\mu_{\max} = 0.6018$ vs. $0.4877\ \text{h}^{-1}$ (`+23.40%`), $RQ = 0.590$ vs. $1.085$, techo `99.35% C` (`0.6340 g/g`) vs. `80.42% C` (`0.5246 g/g`). Sin acoplamiento basal (`EX_4hbz_e = [0, 0]` en `FVA(100%)`). |
| **3. Diseño** | `Tilted-OptKnock`, GPR (`AST`) y ablación | Óptimo global en `max_cost = 2` (`100.7 s` MILP): **`D2_EDD_PYK`** (`ΔpobA Δpyk ΔpykA Δedd`, priorizada frente a la acumulación de KDPG) y `D1_EDA_PYK`. $\mu_{\max} = 0.4034\ \text{h}^{-1}$, $q_{\text{4-HB}} = 1.2366\ \text{mmol gDW}^{-1}\text{h}^{-1}$ (`28.85% C`), $Y_{P/X} = 3.066\ \text{mmol gDW}^{-1}$, umbral `wGCP` en **`91.48%` de $\mu_{\max}$** (`0.3690 h^-1`), cero subproductos orgánicos. |
| **4. Robustez** | Estrés (`ATPM`, $\text{O}_2$), flujos y `AKGDa` | Retención del `90.7%` de $\text{ATPM}_{\text{crit}}$ (`122.5` vs. `135.0`); `-3.4%` $\text{O}_2$ en saturación (`9.43` vs. `9.77`); $Y_{P/X}$ constante sin subproductos en el dominio viable. `CHRPL` aporta `90.26%` de `pyr_c` (*turnover* `-77.7%`). Con `AKGDa >= 0`, se reactivan `CS`/`ICDHyr` (`0.5045`) con `PDH = 0.0` y cambio de $\mu_{\max}$ de `-0.52%`. |

---

## Estructura del repositorio

```text
pputida-4hb-gcp/
├── data/raw/iJN1463.xml                         # SBML original (BiGG), inmutable en disco
├── envs/
│   ├── env_gcp.yml                             # Entorno principal Conda/Mamba (Python 3.10.22)
│   ├── env_memote.yml                          # Entorno aislado para auditoría MEMOTE
│   └── requirements.txt                        # Dependencias pip del flujo principal
├── src/
│   ├── __init__.py
│   ├── config.py                               # Constantes, rutas y metadatos de curación
│   ├── media_and_controls.py                   # Carga inmutable, normalización, M9 y EGCs
│   ├── gem_design_pipeline.py                  # Auditoría de nodos, filtrado 1<=C<=12, GPR, ablación y wGCP
│   └── robustness_analysis.py                  # Barridos ATPM/O2, pFBA/FVA, turnover y AKGDa
├── notebooks/
│   ├── 01_model_audit_memote.ipynb
│   ├── 02_baseline_glycerol_vs_glucose.ipynb
│   ├── 03_strain_design_milp.ipynb
│   └── 04_robustness_and_flux_analysis.ipynb
├── reports/                                    # Reporte snapshot MEMOTE (.html)
├── results/{tables,figures}/                   # Salidas CSV y PNG (300 dpi) reproducibles
├── .gitignore
├── LICENSE
└── README.md
```

---

## Supuestos y curación documentada

Todas las modificaciones se aplican en memoria (`with model:`) sin alterar `data/raw/iJN1463.xml`.

- **Normalización isocarbonada:** `30.0 C-mmol gDW^-1 h^-1` aísla eficiencia estequiométrica y redox; no representa cinética de captación *in vivo*.
- **Restricciones vinculantes (`8` reacciones en `MODEL_CONTEXT_RXNS`):**
  - Sin GPR (`2`): `CYSTL`, `CYSDS`.
  - Promiscuidad enzimática (`1`): `OAADC` (`PP_1024`; inactivada por GPR en `D1_EDA_PYK`, asumida despreciable *in vivo* en `D2_EDD_PYK`).
  - Contexto M9-glicerol aerobio (`4`): `SERD_L`, `MCITL2`, `LDH_D`, `LDH_D2`.
  - Supuesto en metabolismo central (`1`): `ME2` (`PP_5085`, `maeB`; candidata a `ΔmaeB` ante escape en ALE).
- **Redundancia de GPR en MILP:** `AGPOP` comparte GPR con `PYK` (`PP_1362 or PP_4301`). Se bloquea solo en el MILP en espacio de reacciones (`gene_kos=False`) para evitar inflar `k` a `3`; en la validación génica y en la Fase 4 se inactiva por deleción de `pyk`/`pykA`.

---

## Entornos y ejecución

- **`env_gcp` (Python 3.10.22):** ejecución de `01` → `04` (`cobra`, `straindesign`, `pandas`, `numpy`, `matplotlib`, `jupyterlab`).
- **`env_memote`:** generación aislada del reporte `MEMOTE` para evitar conflictos de dependencias.
- **Solver:** `Tilted-OptKnock` fue resuelto con **IBM ILOG CPLEX 22.2** (licencia académica). Las Fases 1, 2 y 4 admiten *solvers* abiertos configurando `SOLVER_NAME` en `src/config.py`.

```bash
conda env create -f envs/env_gcp.yml
conda activate env_gcp
jupyter lab notebooks/
```

```bash
conda env create -f envs/env_memote.yml
conda activate env_memote
memote report snapshot data/raw/iJN1463.xml --filename reports/ijn1463_memote_report.html
```

---

## Referencias

- Bruinsma, L., et al. (2024). Shikimate pathway-Dependent Catabolism: enabling near-to-maximum production yield of aromatics. *bioRxiv*. https://doi.org/10.1101/2024.07.06.602327
- Feist, A. M., et al. (2010). Model-driven evaluation of the production potential for growth-coupled products of *Escherichia coli*. *Metabolic Engineering*, 12(3), 173–186.
- Fritzemeier, C. J., et al. (2017). Erroneous energy-generating cycles in published genome scale metabolic networks: Identification and removal. *PLOS Computational Biology*, 13(4), e1005494.
- King, Z. A., et al. (2016). BiGG Models: A platform for integrating, standardizing and sharing genome-scale models. *Nucleic Acids Research*, 44(D1), D515–D522.
- Lewis, N. E., et al. (2010). Omic data from evolved *E. coli* are consistent with computed optimal growth from genome-scale models. *Molecular Systems Biology*, 6(1), 390.
- Lieven, C., et al. (2020). MEMOTE for standardized genome-scale metabolic model testing. *Nature Biotechnology*, 38(3), 272–276.
- Mahadevan, R., & Schilling, C. H. (2003). The effects of alternate optimal solutions in constraint-based genome-scale metabolic models. *Metabolic Engineering*, 5(4), 264–276.
- Nogales, J., et al. (2020). High-quality genome-scale metabolic modelling of *Pseudomonas putida* highlights its broad metabolic capabilities. *Environmental Microbiology*, 22(1), 255–269.
- Schneider, P., et al. (2022). StrainDesign: A comprehensive Python package for computational design of metabolic networks. *Bioinformatics*, 38(21), 4981–4983.

---

## Licencia

Este proyecto se distribuye bajo la licencia [MIT](LICENSE). El modelo `data/raw/iJN1463.xml` conserva los términos y licencias de su fuente original (BiGG Models / autores de `iJN1463`).