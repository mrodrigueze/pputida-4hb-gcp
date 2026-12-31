<p align="right"><strong>English</strong> | <a href="README.es.md">Español</a></p>

# pputida-4hb-gcp — *In Silico* Growth-Coupled Strain Design of *Pseudomonas putida* KT2440 for 4-Hydroxybenzoate Production

![Model](https://img.shields.io/badge/Model-iJN1463%20(BiGG)-blue)
![MEMOTE](https://img.shields.io/badge/MEMOTE-76%25-brightgreen)
![Tools](https://img.shields.io/badge/COBRApy%20%7C%20StrainDesign-Compatible-informational)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

Reproducible strain design and robustness workflow on the *Pseudomonas putida* KT2440 genome-scale metabolic model **`iJN1463`** (Nogales et al., 2020) to establish **weak growth-coupled production (`wGCP`)** of **4-hydroxybenzoate (4-HB)** on aerobic M9-glycerol (`30.0 C-mmol/gDW/h`), using isocarbon glucose as a reference.

| Property | Value |
| :--- | :--- |
| **Base Model** | `iJN1463` (`data/raw/iJN1463.xml`, immutable on disk) |
| **Organism** | *Pseudomonas putida* KT2440 |
| **Dimensions** | 2,927 reactions · 2,153 metabolites · 1,462 genes |
| **Reference Medium** | Aerobic M9 with glycerol (`10.0 mmol/gDW/h` = `30.0 C-mmol/gDW/h`) |
| **Quality Control** | MEMOTE 76% overall · 0 energy-generating cycles (`ATPM_max = 0.0`) |
| **Designed Strains** | `D1_EDA_PYK` (`ΔpobA Δpyk ΔpykA Δeda`) and `D2_EDD_PYK` (`ΔpobA Δpyk ΔpykA Δedd`) |

---

## Quick Start

```bash
conda env create -f envs/env_gcp.yml
conda activate env_gcp
```

```python
import cobra

model = cobra.io.read_sbml_model("data/raw/iJN1463.xml")
print("Reactions / Metabolites / Genes:", len(model.reactions), len(model.metabolites), len(model.genes))
```

*(M9 medium setup, in-memory context constraints, strain design, and robustness functions are modularized in `src/` and executed sequentially in `notebooks/`.)*

---

## Key Results

### Wild-Type vs. Designed Strains (Aerobic M9-Glycerol, `30.0 C-mmol/gDW/h`)

| Metric | Wild-Type (`WT_Contexto`) | `D1_EDA_PYK` / `D2_EDD_PYK` |
| :--- | :---: | :---: |
| Growth rate (`μ_max`) | 0.6018 h⁻¹ | 0.4034 h⁻¹ |
| Coupled 4-HB export (`q_4-HB` at `μ_max`) | 0.0000 mmol/gDW/h | 1.2366 mmol/gDW/h |
| Carbon yield to 4-HB | 0.00% C | 28.85% C |
| Specific product/biomass yield (`Y_P/X`) | 0.000 mmol/gDW | 3.066 mmol/gDW |
| Growth-coupling threshold (`wGCP`) | Uncoupled | 91.48% of `μ_max` (`0.3690 h⁻¹`) |
| Critical maintenance viability (`ATPM_crit`) | 135.0 mmol/gDW/h | 122.5 mmol/gDW/h (90.7% of WT) |
| Saturation O₂ demand | 9.77 mmol/gDW/h | 9.43 mmol/gDW/h (-3.4%) |
| Organic byproducts across viable range | Ethanol, D-lactate, acetate (low O₂) | None |

### Growth Coupling & Operational Robustness

<p align="center">
  <img src="results/figures/fig02_phase3_design_envelopes.png" alt="4-HB production envelopes on M9-glycerol and M9-glucose" width="680">
</p>

* **Glycerol advantage over glucose (Wild-Type baseline):** at equal carbon intake (`30.0 C-mmol/gDW/h`), glycerol supports faster growth (`0.6018` vs. `0.4877 h⁻¹`, `+23.4%`), a lower respiratory quotient (`RQ = 0.590` vs. `1.085`), and a higher theoretical maximum 4-HB yield (`99.35% C` / `0.6340 g/g` vs. `80.42% C` / `0.5246 g/g`). No basal growth coupling exists in the Wild-Type (`EX_4hbz_e = 0.0`; [`phase2_wt_baseline.csv`](results/tables/phase2_wt_baseline.csv), [`phase2_wt_theoretical_yields.csv`](results/tables/phase2_wt_theoretical_yields.csv)).
* **Coupling mechanism (`D1_EDA_PYK` and `D2_EDD_PYK`):** blocking 4-HB degradation (`ΔpobA`) together with direct pyruvate synthesis (`Δpyk ΔpykA` plus `Δeda` or `Δedd`) forces pyruvate supply through the shikimate pathway (`CHRPL` provides `90.26%` of intracellular pyruvate; total pyruvate turnover drops `-77.7%`). This couples 4-HB export to growth on both glycerol (`1.2366 mmol/gDW/h`, `28.85% C`) and glucose (`1.0087 mmol/gDW/h`, `23.54% C`, threshold `92.80%` of `μ_max`), while increasing flux through the shikimate pathway (`DDPA`–`CHORS`: `0.244` → `1.400 mmol/gDW/h`), erythrose-4-phosphate turnover (`+283.8%`), and NADPH turnover (`+24.4%`) ([`phase3_strain_designs.csv`](results/tables/phase3_strain_designs.csv), [`phase4_flux_redistribution.csv`](results/tables/phase4_flux_redistribution.csv), [`phase4_cofactor_turnover.csv`](results/tables/phase4_cofactor_turnover.csv)).
* **Structural difference between designs (`OAADC`):** context ablation shows that reopening any of the seven shared context reactions breaks coupling in both strains; however, reopening `OAADC` eliminates coupling in `D2_EDD_PYK` (`q_4-HB = 0.0`), whereas `D1_EDA_PYK` stays coupled (`1.2366 mmol/gDW/h`) because `PP_1024` (`eda`) also encodes `OAADC` in `iJN1463` ([`phase3_context_ablation.csv`](results/tables/phase3_context_ablation.csv)).
* **Robustness under energy (`ATPM`) and O₂ stress:** both designs retain `90.7%` of Wild-Type energetic tolerance (`ATPM_crit = 122.5` vs. `135.0 mmol/gDW/h`), require slightly less O₂ at saturation (`9.43` vs. `9.77 mmol/gDW/h`), and keep `Y_P/X` constant (`3.066 mmol/gDW`) with zero organic byproducts across the entire viable domain ([`phase4_robustness_atpm.csv`](results/tables/phase4_robustness_atpm.csv), [`phase4_robustness_o2.csv`](results/tables/phase4_robustness_o2.csv)).
* **Sensitivity to `AKGDa` directionality:** constraining `AKGDa >= 0` reactivates upper TCA (`CS` and `ICDHyr = 0.5045 mmol/gDW/h`) while `PDH` stays at `0.0`, causing a negligible drop in growth (`-0.52%`, `0.4013 h⁻¹`) and keeping `Y_P/X = 3.066 mmol/gDW` unchanged ([`phase4_akgda_sensitivity.csv`](results/tables/phase4_akgda_sensitivity.csv)).

---

## Model Preparation & Context Constraints

All modifications are applied in memory (`with model:`) without altering `data/raw/iJN1463.xml`:

1. **Numerical consistency & M9 medium:** normalized `3,546` reaction bounds to `±1000.0` (difference `< 10⁻¹⁴`) and excluded `9` residual organic exchanges from the default BiGG definition.
2. **Context constraints (`8` reactions in `MODEL_CONTEXT_RXNS`):** blocked `2` reactions without gene-protein-reaction (GPR) support (`CYSTL`, `CYSDS`), `4` reactions inactive under aerobic M9-glycerol (`SERD_L`, `MCITL2`, `LDH_D`, `LDH_D2`), `1` promiscuous activity (`OAADC`, `PP_1024`; inactivated via GPR in `D1_EDA_PYK` and assumed negligible *in vivo* in `D2_EDD_PYK`), and `1` central metabolism assumption (`ME2`, `maeB`; candidate for additional deletion if escape occurs during adaptive laboratory evolution).
3. **Gene-reaction consistency (`AGPOP`):** shares GPR with `PYK` (`PP_1362 or PP_4301`); constrained during reaction-level search to avoid inflating knockout count and automatically inactivated by `Δpyk ΔpykA` in gene-level validation and Phase 4.

---

## Reproducing the Workflow

```bash
# 1. Create Conda environments
conda env create -f envs/env_gcp.yml
conda env create -f envs/env_memote.yml

# 2. Run notebooks sequentially (env_gcp)
conda activate env_gcp
jupyter lab notebooks/
#    01_model_audit_memote.ipynb
#    02_baseline_glycerol_vs_glucose.ipynb
#    03_strain_design_milp.ipynb
#    04_robustness_and_flux_analysis.ipynb

# 3. Generate MEMOTE quality report (env_memote)
conda activate env_memote
memote report snapshot data/raw/iJN1463.xml --filename reports/ijn1463_memote_report.html
```

* **Solver:** bilevel strain design (`Tilted-OptKnock`, Phase 3) was solved using **IBM ILOG CPLEX 22.2** (academic license). Phases 1, 2, and 4 support open-source solvers by setting `SOLVER_NAME` in `src/config.py`.

---

## Repository Structure

```text
pputida-4hb-gcp/
├── data/raw/iJN1463.xml   # Original BiGG SBML model (immutable on disk)
├── envs/                  # Conda environments (env_gcp, env_memote) and requirements.txt
├── src/                   # Modular Python scripts for media, design, and robustness
├── notebooks/             # 01_model_audit_memote → 04_robustness_and_flux_analysis
├── reports/               # MEMOTE snapshot HTML report
├── results/               # Reproducible CSV tables and 300 dpi PNG figures
├── README.md              # Main documentation (English)
└── README.es.md           # Documentation in Spanish
```

---

## Scope & Limitations

* **Isocarbon normalization:** fixing `30.0 C-mmol/gDW/h` compares stoichiometric and redox efficiency between glycerol and glucose; it does not represent *in vivo* uptake kinetics.
* **Weak growth coupling (`wGCP`):** mandatory 4-HB export occurs only near optimal growth (`≥ 91.48%` of `μ_max` on glycerol); at lower growth rates, the minimum feasible export is zero.
* **Experimental escape pathways:** coupling depends on keeping the `8` context reactions inactive—particularly `ME2` (`maeB`) and, in `D2_EDD_PYK`, promiscuous `OAADC` activity—which should be monitored or targeted during experimental validation and adaptive laboratory evolution (ALE).

---

## References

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

## Author & License

**Manuel Isaias Rodriguez Espejo** — [GitHub](https://github.com/mrodrigueze) · [LinkedIn](https://www.linkedin.com/in/mrodrigueze/)  
Released under the [MIT License](LICENSE). `data/raw/iJN1463.xml` retains the original license terms of BiGG Models and the `iJN1463` authors.
