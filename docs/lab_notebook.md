# Lab Notebook — *P. putida* KT2440 (`iJN1463`) hacia 4-HB

## Fase 1: Configuración y auditoría del modelo

### Entorno y base
Entorno `env_gcp` (Python 3.10) con **IBM CPLEX 22.2** verificado sin límites sobre `data/raw/iJN1463.xml` (2,927 reacciones, 2,153 metabolitos, 1,462 genes; crecimiento por defecto = `0.5861 h^-1` en glucosa).

### Resultados clave
* **MEMOTE (`results/memote/iJN1463_report.html`):** 76% global, biomasa positiva y 0.0% en *Consistency* (afectado por el test binario de consistencia estequiométrica en polímeros genéricos como PHA; se validaron directamente la bioenergética y la vía objetivo).
* **Control de ATP (OpenCOBRA + `model.medium`):** Tanto con el modelo cerrado como con solo H2O y O2 abiertos, `ATPM` máximo = `0.000000 mmol/gDW/h` (`optimal`). Sin ciclos generadores de ATP.
* **Ruta de 4-HB y balance:** Todas las reacciones internas pasaron `check_mass_balance()` sin desbalance. La vía de síntesis y exportación funciona de forma nativa y reversible: `CHRPL` (`PP_5317`) -> `UHBZ1t_pp` (`PP_1376`) -> `4HBZtex` (`PP_1383`) -> `EX_4hbz_e`.
* **Rutas competidoras:** Degradación de 4-HB vía `4HBHYOX` (`PP_3537`, *pobA*) y fuga en shiquimato vía `DHSKDH` (`PP_2554`, *quiC*). `HBZOPT` (`PP_5318`, *ubiA*) es esencial para ubiquinona y no se elimina.
* **Pruebas en glicerol (`10.0 mmol/gDW/h`):**
  * *Wild-Type* (control negativo): `mu = 0.6018 h^-1`, `EX_4hbz_e = 0.0`.
  * Máxima exportación teórica: `EX_4hbz_e = 4.2580 mmol/gDW/h` (99.35% del carbono; coherente con el límite físico de `4.2857`).

### Hallazgos a controlar desde la Fase 2
1. **Medio por defecto sucio:** BiGG deja abiertos a `1000.0` nueve compuestos orgánicos/cetonas; se construirá un medio M9 estricto.
2. **Sinks nativos (2):** Mantener `SK_pqqA_kt_c` abierto (requerido para PQQ en biomasa) y vigilar que `SK_PHAg_c` no aporte carbono artificial al aplicar deleciones.
3. **Reacción duplicada en `3dhsk_c`:** `DHQTi_copy1` y `DHQTi_copy2` comparten la misma GPR (`PP_0560 or PP_2407 or PP_3003`), lo que confirma trabajar el diseño a nivel de genes (`gene_kos=True`).

### Decisión
Se aprueba `data/raw/iJN1463.xml` sin ediciones. Siguiente paso: crear `src/media_and_controls.py` y el notebook de línea base de la Fase 2 (glicerol vs. glucosa).

## Fase 2: Línea base y control de sustrato (Glicerol vs. Glucosa)

### Configuración
Se centralizó en `src/media_and_controls.py` un medio mínimo M9 aeróbico estricto (22 sales inorgánicas, cerrando los 9 compuestos orgánicos extra de BiGG) normalizado a `30.0 C-mmol/gDW/h`: **glicerol (`10.0 mmol/gDW/h`)** frente a **glucosa (`5.0 mmol/gDW/h`)**.

### Resultados clave (`notebooks/02_baseline_glycerol_vs_glucose.ipynb`)
* **Hermeticidad y `SK_PHAg_c`:** En M9 sin carbono, tanto biomasa como 4-HB resultaron `infeasible` (por demanda basal de `ATPM`) con `SK_PHAg_c = 0.0`. `PHAg_c` solo opera como andamio de polimerización/despolimerización de PHA y no inyecta carbono libre.
* **Wild-Type (`pFBA`):** A igual entrada de carbono, el glicerol logra mayor crecimiento (`0.6018` vs. `0.4877 h^-1`, +23.4%) y libera 44.3% menos CO2 (`5.7661` vs. `10.3584 mmol/gDW/h`) gracias a su mayor grado de reducción. En ambos sustratos `EX_4hbz_e = 0.0` y `CHRPL = 0.0`.
* **FVA (100% y 90% de `mu_max`):** Al 100%, `EX_4hbz_e` y `CHRPL` son estrictamente `[0.0, 0.0]` (ausencia total de acoplamiento). Al 90% en glicerol, `EX_4hbz_e` llega a `0.43603`, mientras `CHRPL` y `4HBHYOX` alcanzan simultáneamente `1.07264` (y `DHSKDH` `1.83588`), evidenciando que el 4-HB producido puede degradarse internamente si no se bloquean `PP_3537` (*pobA*) y `PP_2554` (*quiC*).
* **Production Envelopes (`results/figures/fig01_wt_production_envelopes.png`):** El espacio factible del glicerol envuelve completamente al de la glucosa en flujo (`4.2580` vs. `3.4465 mmol/gDW/h`), rendimiento de carbono (`99.35%` vs. `80.42%`) y rendimiento másico (`0.6340` vs. `0.5246 g/g`), manteniendo el borde inferior en `0.0`.

### Decisión
`src/media_and_controls.py` queda validado sin modificar `SK_PHAg_c`. Siguiente paso: Fase 3 (reproducción *in silico* del *benchmark* experimental SDC de Bruinsma et al. y búsqueda MILP de cepas con `StrainDesign`).