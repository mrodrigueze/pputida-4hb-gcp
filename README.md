# Diseño *in silico* y análisis de robustez de cepas de *Pseudomonas putida* KT2440 acopladas al crecimiento para la producción de 4-hidroxibenzoato en glicerol (`iJN1463`)

Flujo computacional reproducible de biología de sistemas e ingeniería metabólica basado en el modelo metabólico a escala genómica de *Pseudomonas putida* KT2440 (**`iJN1463`**; Nogales et al., 2020) para identificar, validar y analizar la robustez operativa de cepas con **acoplamiento débil al crecimiento** (*weak growth-coupled production*, `wGCP`) orientadas a la síntesis de **4-hidroxibenzoato (4-HB)** a partir de **glicerol** en medio mínimo M9 aerobio, con glucosa como referencia estequiométrica isocarbonada.

---

## Resumen de resultados clave

| Fase | Análisis | Resultado principal (M9-glicerol, `30.0 C-mmol gDW⁻¹ h⁻¹`) |
| :--- | :--- | :--- |
| **Fase 1** | Auditoría de calidad (`MEMOTE`, EGCs y estabilidad numérica) | `iJN1463` (`2,927` reacciones, `2,153` metabolitos, `1,462` genes); MEMOTE `76%` global; `0` ciclos generadores de energía (`ATPM_max = 0.0`); normalización de `3,546` cotas a `±1000.0` con invarianza `< 1e-14`; exclusión de `9` intercambios orgánicos residuales de BiGG. |
| **Fase 2** | Línea base *Wild-Type* (`pFBA`, `FVA`, envolventes) | Ventaja bioenergética del glicerol vs. glucosa a entrada isocarbonada: $\mu_{\max} = 0.6018$ vs. $0.4877\ \text{h}^{-1}$ (`+23.40%`), $RQ = 0.590$ vs. $1.085$, techo estequiométrico `99.35% C` (`0.6340 g/g`) vs. `80.42% C` (`0.5246 g/g`). Sin acoplamiento basal (`EX_4hbz_e = [0, 0]` en `FVA(100%)`). |
| **Fase 3** | Diseño binivel (`Tilted-OptKnock`), traducción GPR y ablación | Óptimo global en `max_cost = 2` (`100.7 s` en MILP): **`D2_EDD_PYK`** (`ΔpobA Δpyk ΔpykA Δedd`, priorizada por evitar acumulación tóxica de KDPG) y `D1_EDA_PYK` (`ΔpobA Δpyk ΔpykA Δeda`). En M9-glicerol: $\mu_{\max} = 0.4034\ \text{h}^{-1}$, $q_{\text{4-HB}} = 1.2366\ \text{mmol gDW}^{-1}\text{h}^{-1}$ (`28.85% C`), $Y_{P/X} = 3.066\ \text{mmol gDW}^{-1}$, umbral `wGCP` en **`91.48%` de $\mu_{\max}$** (`0.3690 h⁻¹`), cero subproductos orgánicos. |
| **Fase 4** | Robustez operativa (`ATPM`, $\text{O}_2$), flujos (`pFBA`/`FVA`) y `AKGDa` | Retención del `90.7%` de $\text{ATPM}_{\text{crit}}$ (`122.5` vs. `135.0`); `-3.4%` demanda de $\text{O}_2$ en saturación (`9.43` vs. `9.77`); $Y_{P/X} = 3.066$ invariante y cero subproductos en todo el dominio viable. `CHRPL` aporta el `90.26%` de `pyr_c` (`turnover` `-77.7%`). Fijar `AKGDa >= 0` reactiva `CS`/`ICDHyr` (`0.5045`) con `PDH = 0.0` y cambio marginal en $\mu_{\max}$ (`-0.52%`). |

---

## Arquitectura del repositorio

```text
pputida-4hb-gcp/
├── data/
│   └── raw/
│       └── iJN1463.xml                         # Modelo SBML original (BiGG), inmutable en disco
├── envs/
│   ├── env_gcp.yml                             # Entorno principal Conda/Mamba (Python 3.10.22)
│   ├── env_memote.yml                          # Entorno dedicado para auditoría MEMOTE
│   └── requirements.txt                        # Dependencias exactas de Python (pip)
├── src/
│   ├── __init__.py
│   ├── config.py                               # Configuración centralizada y curación documentada
│   ├── media_and_controls.py                   # Carga inmutable, normalización ±1000, M9 y control EGCs
│   ├── gem_design_pipeline.py                  # Auditoría de nodos, filtrado 1<=C<=12, AST GPR, ablación y wGCP
│   └── robustness_analysis.py                  # Barridos ATPM/O2, redistribución pFBA/FVA, turnover y AKGDa
├── notebooks/
│   ├── 01_model_audit_memote.ipynb             # Fase 1: Auditoría de calidad, estabilidad numérica e integridad
│   ├── 02_baseline_glycerol_vs_glucose.ipynb   # Fase 2: Línea base Wild-Type (glicerol vs. glucosa isocarbonada)
│   ├── 03_strain_design_milp.ipynb             # Fase 3: Tilted-OptKnock, validación génica, ablación y envolventes
│   └── 04_robustness_and_flux_analysis.ipynb   # Fase 4: Robustez operativa, mecanismos de flujo y sensibilidad AKGDa
├── reports/                                    # Reporte snapshot MEMOTE (.html)
├── results/
│   ├── tables/                                 # Tablas CSV generadas de forma reproducible
│   └── figures/                                # Figuras PNG (300 dpi) de las Fases 2–4
└── README.md
```

---

## Metodología y transparencia de supuestos

El archivo `data/raw/iJN1463.xml` nunca se altera en disco; todas las curaciones, medios y deleciones se aplican en memoria mediante contextos temporales (`with model:`) siguiendo las prácticas recomendadas de `COBRApy` y `StrainDesign`.

1. **Medio mínimo M9 estricto y normalización isocarbonada (`30.0 C-mmol gDW⁻¹ h⁻¹`):** se cierran los `9` intercambios orgánicos/xenobióticos abiertos por defecto en BiGG y se fija el ingreso de glicerol (`10.0 mmol gDW⁻¹ h⁻¹`) o glucosa (`5.0 mmol gDW⁻¹ h⁻¹`) como referencia estequiométrica isocarbonada (distinguiendo eficiencia estequiométrica/redox de cinética de captación *in vivo*).
2. **Clasificación explícita de las `8` restricciones de curación y contexto (`src/config.py`):**
   * **Curación de red — reacciones huérfanas sin GPR (`2`):** `CYSTL`, `CYSDS`.
   * **Curación de promiscuidad enzimática (`1`):** `OAADC` (`PP_1024`, actividad secundaria OAA-descarboxilasa de `Eda` sin cota cinética). La ablación *leave-one-out* muestra que `D1_EDA_PYK` la elimina estructuralmente por GPR, mientras `D2_EDD_PYK` requiere que dicha actividad promiscua sea despreciable *in vivo*.
   * **Contexto fisiológico en M9-glicerol aerobio (`4`):** `SERD_L`, `MCITL2`, `LDH_D`, `LDH_D2`.
   * **Supuesto operativo en metabolismo central (`1`):** `ME2` (`PP_5085`, enzima málica), declarada explícitamente como principal vía potencial de escape evolutivo y candidata a 5.ª deleción (`ΔmaeB`) si ocurre desacoplamiento durante evolución adaptativa (ALE).
3. **Separación entre MILP en espacio de reacciones y validación génica:** `AGPOP` comparte exactamente la misma GPR que `PYK` (`PP_1362 or PP_4301`), por lo que se restringe como bloqueo auxiliar exclusivamente durante el MILP (`gene_kos=False`) para preservar la cardinalidad mínima (`k = 2`), y **no** se restringe manualmente en la validación génica ni en la Fase 4, donde se inactiva automáticamente al delecionar `pyk` y `pykA`.

---

## Instalación y reproducibilidad

### Requisitos

* **Entorno principal (`env_gcp`, Python 3.10.22):** ejecuta todo el flujo de simulaciones, diseño MILP y análisis de robustez (`cobra`, `straindesign`, `pandas`, `numpy`, `matplotlib`, `jupyterlab`).
* **Entorno de auditoría (`env_memote`):** entorno aislado dedicado exclusivamente a generar el reporte estandarizado `MEMOTE`, evitando conflictos de dependencias con `StrainDesign`.
* **Solver de optimización:**
  * Las optimizaciones MILP de la Fase 3 (`Tilted-OptKnock`) fueron ejecutadas con **IBM ILOG CPLEX 22.2** (licencia académica) para garantizar convergencia global exacta (`~101 s`).
  * Las Fases 1, 2 y 4 (FBA, pFBA, FVA y barridos operativos) son compatibles con solvers abiertos (`glpk`, `scip`) ajustando `SOLVER_NAME` en `src/config.py`.

### Configuración de entornos

1. **Entorno principal (`env_gcp`):**

```bash
conda env create -f envs/env_gcp.yml
conda activate env_gcp
```

*(Alternativa con `pip` sobre un entorno virtual de Python 3.10.22: `pip install -r envs/requirements.txt`)*

2. **Entorno de auditoría MEMOTE (`env_memote`):**

```bash
conda env create -f envs/env_memote.yml
conda activate env_memote
memote report snapshot data/raw/iJN1463.xml --filename reports/ijn1463_memote_report.html
```

### Ejecución secuencial

Con el entorno `env_gcp` activo, ejecutar los cuadernos en orden (`01` → `04`) desde `notebooks/`:

```bash
conda activate env_gcp
jupyter lab notebooks/
```

Cada cuaderno verifica invariantes críticos mediante sentencias `assert` y exporta automáticamente sus tablas (`results/tables/`) y figuras (`results/figures/`).

---

## Referencias principales

* Bruinsma, L., Batianis, C., Moreno Paz, S., Kurnia, K., Dirkmaat, J. J., Müller, A., Juncosa Nunez, J., Weusthuis, R. A., & Martins dos Santos, V. A. P. (2024). Shikimate pathway-Dependent Catabolism: enabling near-to-maximum production yield of aromatics. *bioRxiv*. https://doi.org/10.1101/2024.07.06.602327
* Ebrahim, A., Lerman, J. A., Palsson, B. Ø., & Hyduke, D. R. (2013). COBRApy: COnstraints-Based Reconstruction and Analysis for Python. *BMC Systems Biology*, 7, 74.
* Feist, A. M., Zielinski, D. C., Orth, J. D., Schellenberger, J., Herrgard, M. J., & Palsson, B. Ø. (2010). Model-driven evaluation of the production potential for growth-coupled products of *Escherichia coli*. *Metabolic Engineering*, 12(3), 173–186.
* Fritzemeier, C. J., Hartleb, D., Szappanos, B., Papp, B., & Lercher, M. J. (2017). Erroneous energy-generating cycles in published genome scale metabolic networks: Identification and removal. *PLOS Computational Biology*, 13(4), e1005494.
* King, Z. A., Lu, J., Dräger, A., Miller, P., Federowicz, S., Lerman, J. A., Ebrahim, A., Palsson, B. Ø., & Lewis, N. E. (2016). BiGG Models: A platform for integrating, standardizing and sharing genome-scale models. *Nucleic Acids Research*, 44(D1), D515–D522.
* Lewis, N. E., et al. (2010). Omic data from evolved *E. coli* are consistent with computed optimal growth from genome-scale models. *Molecular Systems Biology*, 6(1), 390.
* Lieven, C., et al. (2020). MEMOTE for standardized genome-scale metabolic model testing. *Nature Biotechnology*, 38(3), 272–276.
* Mahadevan, R., & Schilling, C. H. (2003). The effects of alternate optimal solutions in constraint-based genome-scale metabolic models. *Metabolic Engineering*, 5(4), 264–276.
* Nogales, J., et al. (2020). High-quality genome-scale metabolic modelling of *Pseudomonas putida* highlights its broad metabolic capabilities. *Environmental Microbiology*, 22(1), 255–269.
* Schneider, P., Bekiaris, P. S., von Kamp, A., & Klamt, S. (2022). StrainDesign: A comprehensive Python package for computational design of metabolic networks. *Bioinformatics*, 38(21), 4981–4983.