<p align="right"><a href="README.md">English</a> | <strong>Español</strong></p>

# pputida-4hb-gcp — Diseño *in silico* de cepas de *Pseudomonas putida* KT2440 acopladas al crecimiento para producción de 4-hidroxibenzoato

![Modelo](https://img.shields.io/badge/Modelo-iJN1463%20(BiGG)-blue)
![MEMOTE](https://img.shields.io/badge/MEMOTE-76%25-brightgreen)
![Herramientas](https://img.shields.io/badge/COBRApy%20%7C%20StrainDesign-Compatible-informational)
![Licencia](https://img.shields.io/badge/Licencia-MIT-lightgrey)

Flujo reproducible de diseño de cepas y análisis de robustez sobre el modelo metabólico a escala genómica **`iJN1463`** de *Pseudomonas putida* KT2440 (Nogales et al., 2020), orientado a establecer **acoplamiento débil al crecimiento (`wGCP`)** para la producción de **4-hidroxibenzoato (4-HB)** en medio mínimo M9 aerobio con **glicerol** (`30.0 C-mmol/gDW/h`), empleando glucosa como referencia isocarbonada.

| Propiedad | Valor |
| :--- | :--- |
| **Modelo base** | `iJN1463` (`data/raw/iJN1463.xml`, inmutable en disco) |
| **Organismo** | *Pseudomonas putida* KT2440 |
| **Dimensiones** | 2,927 reacciones · 2,153 metabolitos · 1,462 genes |
| **Medio de referencia** | M9 aerobio con glicerol (`10.0 mmol/gDW/h` = `30.0 C-mmol/gDW/h`) |
| **Control de calidad** | MEMOTE 76% global · 0 ciclos generadores de energía (`ATPM_max = 0.0`) |
| **Cepas diseñadas** | `D1_EDA_PYK` (`ΔpobA Δpyk ΔpykA Δeda`) y `D2_EDD_PYK` (`ΔpobA Δpyk ΔpykA Δedd`) |

---

## Inicio rápido

```bash
conda env create -f envs/env_gcp.yml
conda activate env_gcp
```

```python
import cobra

model = cobra.io.read_sbml_model("data/raw/iJN1463.xml")
print("Reacciones / Metabolitos / Genes:", len(model.reactions), len(model.metabolites), len(model.genes))
```

*(La configuración del medio M9, las restricciones de contexto en memoria, el diseño de cepas y el análisis de robustez están modularizados en `src/` y ejecutados paso a paso en `notebooks/`.)*

---

## Resultados clave

### *Wild-Type* vs. cepas diseñadas (M9-glicerol aerobio, `30.0 C-mmol/gDW/h`)

| Indicador | *Wild-Type* (`WT_Contexto`) | `D1_EDA_PYK` / `D2_EDD_PYK` |
| :--- | :---: | :---: |
| Tasa de crecimiento (`μ_max`) | 0.6018 h⁻¹ | 0.4034 h⁻¹ |
| Exportación acoplada de 4-HB (`q_4-HB` en `μ_max`) | 0.0000 mmol/gDW/h | 1.2366 mmol/gDW/h |
| Rendimiento de carbono hacia 4-HB | 0.00% C | 28.85% C |
| Rendimiento específico producto/biomasa (`Y_P/X`) | 0.000 mmol/gDW | 3.066 mmol/gDW |
| Umbral de acoplamiento (`wGCP`) | Sin acoplamiento | 91.48% de `μ_max` (`0.3690 h⁻¹`) |
| Mantenimiento crítico de viabilidad (`ATPM_crit`) | 135.0 mmol/gDW/h | 122.5 mmol/gDW/h (90.7% del WT) |
| Demanda de O₂ en saturación | 9.77 mmol/gDW/h | 9.43 mmol/gDW/h (-3.4%) |
| Subproductos orgánicos en el rango viable | Etanol, D-lactato, acetato (bajo O₂) | Ninguno |

### Acoplamiento al crecimiento y robustez operativa

<p align="center">
  <img src="results/figures/fig02_phase3_design_envelopes.png" alt="Envolventes de producción de 4-HB en M9-glicerol y M9-glucosa" width="680">
</p>

* **Ventaja del glicerol frente a glucosa (línea base *Wild-Type*):** a igual aporte de carbono (`30.0 C-mmol/gDW/h`), el glicerol permite mayor crecimiento (`0.6018` vs. `0.4877 h⁻¹`, `+23.4%`), menor cociente respiratorio (`RQ = 0.590` vs. `1.085`) y mayor rendimiento teórico máximo de 4-HB (`99.35% C` / `0.6340 g/g` vs. `80.42% C` / `0.5246 g/g`). En estado nativo no existe acoplamiento basal (`EX_4hbz_e = 0.0`; [`phase2_wt_baseline.csv`](results/tables/phase2_wt_baseline.csv), [`phase2_wt_theoretical_yields.csv`](results/tables/phase2_wt_theoretical_yields.csv)).
* **Mecanismo de acoplamiento (`D1_EDA_PYK` y `D2_EDD_PYK`):** bloquear la degradación de 4-HB (`ΔpobA`) junto con la síntesis directa de piruvato (`Δpyk ΔpykA` más `Δeda` o `Δedd`) obliga a la célula a abastecerse de piruvato mediante la vía del shiquimato (`CHRPL` aporta el `90.26%` del piruvato intracelular; el recambio total de piruvato cae `-77.7%`). Esto acopla la exportación de 4-HB al crecimiento tanto en glicerol (`1.2366 mmol/gDW/h`, `28.85% C`) como en glucosa (`1.0087 mmol/gDW/h`, `23.54% C`, umbral `92.80%` de `μ_max`), aumentando el flujo por la vía del shiquimato (`DDPA`–`CHORS`: `0.244` → `1.400 mmol/gDW/h`), el recambio de eritrosa-4-fosfato (`+283.8%`) y el de NADPH (`+24.4%`) ([`phase3_strain_designs.csv`](results/tables/phase3_strain_designs.csv), [`phase4_flux_redistribution.csv`](results/tables/phase4_flux_redistribution.csv), [`phase4_cofactor_turnover.csv`](results/tables/phase4_cofactor_turnover.csv)).
* **Diferencia estructural entre diseños (`OAADC`):** el análisis de ablación muestra que reabrir cualquiera de las siete reacciones compartidas de contexto rompe el acoplamiento en ambas cepas; sin embargo, reabrir `OAADC` anula el acoplamiento en `D2_EDD_PYK` (`q_4-HB = 0.0`), mientras que `D1_EDA_PYK` permanece acoplada (`1.2366 mmol/gDW/h`) porque `PP_1024` (`eda`) también codifica `OAADC` en `iJN1463` ([`phase3_context_ablation.csv`](results/tables/phase3_context_ablation.csv)).
* **Robustez frente a estrés energético (`ATPM`) y de oxígeno:** ambos diseños retienen el `90.7%` de la tolerancia energética del *Wild-Type* (`ATPM_crit = 122.5` vs. `135.0 mmol/gDW/h`), requieren ligeramente menos O₂ en saturación (`9.43` vs. `9.77 mmol/gDW/h`) y mantienen constante `Y_P/X` (`3.066 mmol/gDW`) con cero subproductos orgánicos en todo el rango viable ([`phase4_robustness_atpm.csv`](results/tables/phase4_robustness_atpm.csv), [`phase4_robustness_o2.csv`](results/tables/phase4_robustness_o2.csv)).
* **Sensibilidad a la direccionalidad de `AKGDa`:** restringir `AKGDa >= 0` reactiva el ciclo de Krebs superior (`CS` e `ICDHyr = 0.5045 mmol/gDW/h`) manteniendo `PDH = 0.0`, con una variación mínima en crecimiento (`-0.52%`, `0.4013 h⁻¹`) y sin modificar `Y_P/X` (`3.066 mmol/gDW`) ([`phase4_akgda_sensitivity.csv`](results/tables/phase4_akgda_sensitivity.csv)).

---

## Preparación del modelo y restricciones de contexto

Todas las modificaciones se aplican en memoria (`with model:`) sin alterar `data/raw/iJN1463.xml`:

1. **Consistencia numérica y medio M9:** normalización de `3,546` cotas de reacción a `±1000.0` (diferencia `< 10⁻¹⁴`) y exclusión de `9` intercambios orgánicos residuales de la definición original en BiGG.
2. **Restricciones de contexto (`8` reacciones en `MODEL_CONTEXT_RXNS`):** bloqueo de `2` reacciones sin soporte gen-proteína-reacción (`CYSTL`, `CYSDS`), `4` reacciones inactivas en M9-glicerol aerobio (`SERD_L`, `MCITL2`, `LDH_D`, `LDH_D2`), `1` actividad promiscua (`OAADC`, `PP_1024`; inactivada por GPR en `D1_EDA_PYK` y asumida despreciable *in vivo* en `D2_EDD_PYK`) y `1` supuesto en metabolismo central (`ME2`, `maeB`, candidata a deleción adicional si surge escape durante evolución adaptativa en laboratorio).
3. **Consistencia génica (`AGPOP`):** comparte regla GPR con `PYK` (`PP_1362 or PP_4301`); se restringe durante la búsqueda a nivel de reacciones para no inflar el número de cortes y queda inactivada automáticamente por `Δpyk ΔpykA` en la validación génica y en la Fase 4.

---

## Reproducción del flujo

```bash
# 1. Crear entornos Conda
conda env create -f envs/env_gcp.yml
conda env create -f envs/env_memote.yml

# 2. Ejecutar cuadernos en orden (env_gcp)
conda activate env_gcp
jupyter lab notebooks/
#    01_model_audit_memote.ipynb
#    02_baseline_glycerol_vs_glucose.ipynb
#    03_strain_design_milp.ipynb
#    04_robustness_and_flux_analysis.ipynb

# 3. Generar reporte de calidad MEMOTE (env_memote)
conda activate env_memote
memote report snapshot data/raw/iJN1463.xml --filename reports/ijn1463_memote_report.html
```

* **Solver:** el diseño binivel (`Tilted-OptKnock`, Fase 3) se resolvió con **IBM ILOG CPLEX 22.2** (licencia académica). Las Fases 1, 2 y 4 admiten *solvers* abiertos configurando `SOLVER_NAME` en `src/config.py`.

---

## Estructura del repositorio

```text
pputida-4hb-gcp/
├── data/raw/iJN1463.xml   # Modelo SBML original de BiGG (inmutable en disco)
├── envs/                  # Entornos Conda (env_gcp, env_memote) y requirements.txt
├── src/                   # Módulos Python de medio, diseño de cepas y robustez
├── notebooks/             # 01_model_audit_memote → 04_robustness_and_flux_analysis
├── reports/               # Reporte snapshot HTML de MEMOTE
├── results/               # Tablas CSV y figuras PNG (300 dpi) reproducibles
├── README.md              # Documentación principal (inglés)
└── README.es.md           # Documentación en español
```

---

## Alcance y limitaciones

* **Normalización isocarbonada:** fijar `30.0 C-mmol/gDW/h` compara la eficiencia estequiométrica y redox entre glicerol y glucosa; no representa cinética real de captación *in vivo*.
* **Acoplamiento débil (`wGCP`):** la exportación obligatoria de 4-HB ocurre únicamente cerca del crecimiento óptimo (`≥ 91.48%` de `μ_max` en glicerol); a tasas de crecimiento menores, el flujo mínimo factible es cero.
* **Rutas de escape experimental:** el acoplamiento depende de mantener inactivas las `8` reacciones de contexto —en particular `ME2` (`maeB`) y, en `D2_EDD_PYK`, la actividad promiscua de `OAADC`—, por lo que deberían monitorearse o eliminarse durante validación experimental y evolución adaptativa en laboratorio (ALE).

---

## Referencias

* Bruinsma, L., et al. (2024). Shikimate pathway-Dependent Catabolism: enabling near-to-maximum production yield of aromatics. *bioRxiv*. https://doi.org/10.1101/2024.07.06.602327
* Feist, A. M., et al. (2010). Model-driven evaluation of the production potential for growth-coupled products of *Escherichia coli*. *Metabolic Engineering*, 12(3), 173–186.
* Fritzemeier, C. J., et al. (2017). Erroneous energy-generating cycles in published genome scale metabolic networks. *PLOS Computational Biology*, 13(4), e1005494.
* King, Z. A., et al. (2016). BiGG Models: A platform for integrating, standardizing and sharing genome-scale models. *Nucleic Acids Research*, 44(D1), D515–D522.
* Lewis, N. E., et al. (2010). Omic data from evolved *E. coli* are consistent with computed optimal growth from genome-scale models. *Molecular Systems Biology*, 6(1), 390.
* Lieven, C., et al. (2020). MEMOTE for standardized genome-scale metabolic model testing. *Nature Biotechnology*, 38(3), 272–276.
* Mahadevan, R., & Schilling, C. H. (2003). The effects of alternate optimal solutions in constraint-based genome-scale metabolic models. *Metabolic Engineering*, 5(4), 264–276.
* Nogales, J., et al. (2020). High-quality genome-scale metabolic modelling of *Pseudomonas putida* highlights its broad metabolic capabilities. *Environmental Microbiology*, 22(1), 255–269.
* Schneider, P., et al. (2022). StrainDesign: A comprehensive Python package for computational design of metabolic networks. *Bioinformatics*, 38(21), 4981–4983.

---

## Autor y licencia

**Manuel Isaias Rodriguez Espejo** — [GitHub](https://github.com/mrodrigueze) · [LinkedIn](https://www.linkedin.com/in/mrodrigueze/)  
Distribuido bajo la [Licencia MIT](LICENSE). El modelo `data/raw/iJN1463.xml` conserva los términos de licencia originales de BiGG Models y los autores de `iJN1463`.
