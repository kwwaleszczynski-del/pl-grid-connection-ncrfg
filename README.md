# Grid connection studies and non-firm capacity on Polish MV/110 kV feeders

[![tests](https://github.com/kwwaleszczynski-del/pl-grid-connection-ncrfg/actions/workflows/ci.yml/badge.svg)](https://github.com/kwwaleszczynski-del/pl-grid-connection-ncrfg/actions/workflows/ci.yml)

Two physical limits of the distribution network stand in the way of medium-voltage (15 kV) solar PV and onshore
wind plants: voltage rise at the point of common coupling (PCC) on long overhead rural feeders, and reverse power
flow through the 110/15 kV substation transformers when one of them is out of service (`N-1`). Refusals of grid
connection conditions (*odmowy wydania warunków przyłączenia*) in Poland also stem from limits this model does not
cover, such as constraints of the 110 kV distribution network and of the transmission network operated by PSE,
short-circuit levels and protection; the repository makes no claim about how often each cause occurs.

This repository models a **synthetic** Polish 110/15 kV primary substation (*Główny Punkt Zasilający*, GPZ, two
parallel 25 MVA on-load tap-changing transformers) and four radial 15 kV feeders built from catalogue conductor data,
and solves it with a polar Newton-Raphson AC power flow (`Ybus`). On top of the solver it evaluates:

1. **Hosting capacity by feeder type and reactive control**: largest plant that keeps every bus at or below
   $`1.05\text{ pu}`$ and every branch within its ampacity, by binary search over the AC power flow, for unity power
   factor, a $`\cos\varphi(P)`$ characteristic and a $`Q(U)`$ droop (characteristics defined in EN 50549-2; see
   Method for what NC RfG requires).
2. **Sensitivity of that result** to the $`Q(U)`$ settings, the voltage limit, the busbar voltage set point and
   the conductor temperature.
3. **Annual reactive energy and losses** of $`\cos\varphi(P)`$ vs $`Q(U)`$ from an hourly power flow over the year.
4. **Export caps**: the annual energy cost of capping active export below installed capacity, with and without a
   co-located battery (hourly state-of-charge model).
5. **GPZ under `N-1` over a year**: hourly power flow with one transformer out for a firm PV plant, an oversized PV
   plant behind an export cap, and PV + wind + battery sharing one connection (cable pooling).
6. **Solver verification** against the closed-form 2-bus power flow solution.

Every number in this README is produced by `python -m grid_ncrfg run`, stored in [`results/`](results/) and written
into this file from a template by the same run; the network, the load and the wind profile are synthetic and PV is
one PVGIS year, so the results illustrate mechanisms, not a real substation or a DSO decision.

Interactive dashboard: https://kwwaleszczynski-del.github.io/pl-grid-connection-ncrfg/

## Key results

### 1. Hosting capacity by feeder and reactive control regime

Minimum daytime load, plant at rated output, GPZ 15 kV busbar held at $`1.000\text{ pu}`$ by the OLTC, one 25 MVA
transformer out of service (`N-1`), line resistance at 20 °C. Feeder plants sit at the feeder end (75 % at the last
bus, 25 % one bus upstream); the GPZ row is new generation on the 15 kV busbar through a dedicated bay, with
8 MW of existing busbar PV at full output. Capacities are rounded down to 10 kW.

| Location | Topology | 1. $`\cos\varphi = 1`$ | 2. $`\cos\varphi(P)`$, 0.95 ind at $`P_n`$ | 3. $`Q(U)`$ droop | Binding constraint |
|---|---|---:|---:|---:|---|
| **Feeder F1** | 14.2 km overhead `AFL-6 120/70/50`, $`R/X = 1.33`$ | 2.30 MW | 3.21 MW (+39.6 %) | 3.11 MW (+35.2 %) | PCC voltage (1.05 pu) |
| **Feeder F2** | 9.6 km `NA2XS(F)2Y 1x150` + `AFL-6 70`, $`R/X = 1.39`$ | 4.64 MW | 6.31 MW (+36.0 %) | 6.18 MW (+33.2 %) | PCC voltage (1.05 pu) |
| **Feeder F3** | 6.4 km cable `NA2XS(F)2Y 1x240`, $`R/X = 1.17`$ | 11.41 MW | 10.77 MW (-5.6 %) | 11.33 MW (-0.7 %) | Thermal ampacity (I_dd) |
| **GPZ 15 kV busbar** | `N-1`: 1 x 25 MVA in service, 8 MW existing PV | 21.54 MW | 19.59 MW (-9.1 %) | 21.54 MW (+0.0 %) | N-1 transformer (25 MVA) |

- **With this study's control settings, reactive control lifts the long overhead feeder by 39.6 %
  ($`\cos\varphi(P)`$) and 35.2 % ($`Q(U)`$), from 2.30 MW to 3.21 MW and 3.11 MW.** F1
  ($`R = 6.46\ \Omega`$, $`X = 4.84\ \Omega`$) is voltage-limited; absorbing reactive power through $`X`$
  offsets part of the $`P R`$ voltage rise. The settings (maximum $`Q`$, deadband, saturation voltage, the 50 % knee
  of $`\cos\varphi(P)`$) are assumptions without a source in the Polish requirements of general application or a
  DSO grid code, and the two percentages move with them (section 1a).
- **The two modes end up close by construction, not because they are equally good.** The $`Q(U)`$ characteristic
  saturates at $`1.05\text{ pu}`$, the same value as the voltage limit, so at its hosting capacity the $`Q(U)`$ plant
  absorbs its full $`Q_{\max} = 0.33\,P_n`$ at the PCC bus (1.00 of $`Q_{\max}`$), which is what
  $`\cos\varphi(P)`$ absorbs at rated output ($`\tan(\arccos 0.95) = 0.329`$). The remaining
  100 kW gap comes from the upstream plant bus, where $`Q(U)`$ sees a lower voltage. Whether
  $`Q(U)`$ comes out ahead, level or behind is decided by where its curve sits relative to the limit.
- **On the cable feeder reactive absorption costs capacity.** F3 is thermally limited (PCC voltage only
  1.0340 pu at full ampacity). $`\cos\varphi(P)`$ adds 3.54 Mvar of reactive current and lowers the
  capacity by 5.6 %, while $`Q(U)`$ absorbs 1.14 Mvar and costs 0.7 %.
- **Modern Al XLPE cables do not have a low $`R/X`$.** With catalogue data the F3 cable has $`R/X = 1.17`$; it
  hosts more than F1 because its resistance is 8.1 times smaller, not because of the ratio.
- **At the regulated GPZ busbar $`Q(U)`$ stays idle** (the OLTC holds the voltage inside the deadband), so it matches
  unity power factor at 21.54 MW. $`\cos\varphi(P)`$ absorbs 6.44 Mvar that the remaining 25 MVA
  transformer must also carry, which lowers the busbar capacity by 9.1 %.

![Hosting capacity and F1 voltage profile](docs/img/hosting_capacity.png)

### 1a. Sensitivity of the Feeder F1 hosting capacity

Each row changes one assumption of section 1 (same network, `N-1`, minimum load). The last column is the reactive
power of the $`Q(U)`$ plant at its PCC bus at its hosting capacity, as a share of that bus's $`Q_{\max}`$
([`results/hosting_sensitivity.csv`](results/hosting_sensitivity.csv)).

| Assumption | Case | 1. $`\cos\varphi = 1`$ | 2. $`\cos\varphi(P)`$ | 3. $`Q(U)`$ | $`Q(U)`$ share of $`Q_{\max}`$ at its limit |
|---|---|---:|---:|---:|---:|
| **Baseline** | busbar 1.00 pu, limit 1.05 pu, R at 20 °C, Q(U) 0.98-1.02 / 0.95-1.05 pu, Qmax 0.33 Pn | 2.30 MW | 3.21 MW (+39.6 %) | 3.11 MW (+35.2 %) | 1.00 |
| Q(U) curve | Q(U) saturation at 1.08 pu (instead of 1.05 pu) | 2.30 MW | 3.21 MW (+39.6 %) | 2.64 MW (+14.8 %) | 0.50 |
| Q(U) curve | Q(U) deadband 0.95-1.05 pu, saturation 0.92 / 1.08 pu | 2.30 MW | 3.21 MW (+39.6 %) | 2.30 MW (+0.0 %) | 0.00 |
| Q(U) curve | Q(U) Qmax 0.48 Pn (cos phi = 0.90 at Pn) | 2.30 MW | 3.21 MW (+39.6 %) | 3.77 MW (+63.9 %) | 1.00 |
| Voltage limit | voltage limit 1.04 pu | 1.88 MW | 2.61 MW (+38.8 %) | 2.26 MW (+20.2 %) | 0.67 |
| Voltage limit | voltage limit 1.03 pu | 1.48 MW | 2.03 MW (+37.2 %) | 1.60 MW (+8.1 %) | 0.33 |
| Busbar set point | GPZ busbar held at 1.02 pu | 1.50 MW | 2.06 MW (+37.3 %) | 2.02 MW (+34.7 %) | 1.00 |
| Busbar set point | GPZ busbar held at 1.03 pu | 1.11 MW | 1.50 MW (+35.1 %) | 1.49 MW (+34.2 %) | 1.00 |
| Conductor temperature | line resistance at 50 °C (instead of 20 °C) | 2.07 MW | 2.76 MW (+33.3 %) | 2.69 MW (+30.0 %) | 1.00 |

- **$`Q(U)`$ curve.** Moving the saturation to $`1.08\text{ pu}`$ leaves the plant at 0.50 of
  $`Q_{\max}`$ when the PCC reaches $`1.05\text{ pu}`$, and the $`Q(U)`$ gain falls to 14.8 %
  (2.64 MW). A deadband reaching up to the limit ($`0.95`$-$`1.05\text{ pu}`$) means $`Q(U)`$ never acts
  before the limit and hosts the same 2.30 MW as unity power factor. A larger $`Q_{\max} = 0.48\,P_n`$
  ($`\cos\varphi = 0.90`$) gives 63.9 % (3.77 MW) but needs an inverter rated for
  1.11 $`P_n`$ of apparent power. $`\cos\varphi(P)`$ does not depend on these settings.
- **Voltage limit.** With a limit of $`1.03\text{ pu}`$ the unity hosting capacity drops to 1.48 MW;
  $`\cos\varphi(P)`$ keeps 37.2 % but $`Q(U)`$ only 8.1 %, because its curve reaches
  0.33 of $`Q_{\max}`$ at $`1.03\text{ pu}`$ (0.67 at $`1.04\text{ pu}`$). DSO planning
  criteria for the voltage change caused by generation can be stricter than the full $`+5\%`$ band used here; the
  applicable criterion is set in the IRiESD of the DSO and the connection conditions and must be verified.
- **Busbar set point.** If the OLTC holds the busbar at $`1.02`$ or $`1.03\text{ pu}`$ instead of $`1.00`$, less of the
  band is left for generation: unity hosting capacity 1.50 MW (-34.8 %) and 1.11 MW
  (-51.7 %). The relative gain of $`Q(U)`$ stays similar (+34.7 %, +34.2 %) because its saturation still
  coincides with the limit.
- **Conductor temperature.** With line resistance at 50 °C instead of the 20 °C catalogue value the hosting capacity
  changes by -10.0 % / -14.0 % / -13.5 % (unity / $`\cos\varphi(P)`$ / $`Q(U)`$): the 20 °C resistance overstates the
  voltage-limited hosting capacity by about a tenth.

### 2. Annual reactive energy and losses: $`Q(U)`$ deadband vs $`\cos\varphi(P)`$

Hourly AC power flow over all 4,082 generating hours of the PVGIS year for a PV plant on Feeder F1, both GPZ
transformers in service, load following the hourly load profile, at two plant sizes: the $`Q(U)`$ hosting capacity
(3.11 MW), where unity power factor would breach the voltage limit, and the unity-power-factor hosting capacity
(2.30 MW), where no control is needed. Extra losses are the feeder $`I^2 R`$ losses minus those at
$`\cos\varphi = 1`$ in the same hour.

| Plant | Control regime | Hours with a feeder bus above 1.05 pu | Hours absorbing Q | Reactive energy absorbed | Extra feeder losses | Highest PCC voltage |
|---|---|---:|---:|---:|---:|---:|
| 3.11 MW (Q(U) hosting capacity) | $`\cos\varphi = 1`$ | 264 h | 0 h | 0.0 Mvarh | - | 1.0631 pu |
| 3.11 MW (Q(U) hosting capacity) | $`\cos\varphi(P)`$ | 0 h | 1,103 h | 552.2 Mvarh | 15.52 MWh/yr | 1.0432 pu |
| 3.11 MW (Q(U) hosting capacity) | $`Q(U)`$ | 0 h | 1,153 h | 418.1 Mvarh | 10.38 MWh/yr | 1.0465 pu |
| 2.30 MW (unity-power-factor hosting capacity) | $`\cos\varphi = 1`$ | 0 h | 0 h | 0.0 Mvarh | - | 1.0440 pu |
| 2.30 MW (unity-power-factor hosting capacity) | $`\cos\varphi(P)`$ | 0 h | 1,103 h | 408.4 Mvarh | 9.22 MWh/yr | 1.0298 pu |
| 2.30 MW (unity-power-factor hosting capacity) | $`Q(U)`$ | 0 h | 785 h | 118.4 Mvarh | 1.80 MWh/yr | 1.0365 pu |

- **Where control is needed (3.11 MW, unity power factor above 1.05 pu in 264 hours), $`Q(U)`$
  absorbs 24.3 % less reactive energy than $`\cos\varphi(P)`$ (418.1 vs 552.2 Mvarh) and causes
  33.1 % less extra line loss (10.38 vs 15.52 MWh/yr).** $`Q(U)`$ absorbs in
  1,153 hours, whenever the PCC voltage is above the deadband, mostly well below its maximum;
  $`\cos\varphi(P)`$ absorbs in 1,103 hours, whenever output exceeds 50 % of $`P_n`$, at a rate set by
  output alone.
- At 2.30 MW the highest PCC voltage at unity power factor is 1.0440 pu (0 hours above
  1.05 pu), so neither mode is needed; $`Q(U)`$ then absorbs 71.0 % less reactive energy and causes
  80.5 % less extra loss. That larger reduction measures how wasteful $`\cos\varphi(P)`$ is on a plant that
  needs no control, not the advantage of $`Q(U)`$ where control matters.
- In absolute terms the extra losses are small (15.52 MWh/yr against 3,892 MWh of annual PV output
  at 3.11 MW); the larger difference is the reactive energy the DSO network has to supply.

![Sunniest May-June week voltage and Q(U) profile](docs/img/voltage_qu_profile.png)

The figure shows 26 May-1 Jun (the sunniest May-June week of the PVGIS year) for a 3.11 MW plant on F1, its
$`Q(U)`$ hosting capacity: the highest PCC voltage is 1.0618 pu at unity power factor, 1.0426 pu
with $`\cos\varphi(P)`$ and 1.0458 pu with $`Q(U)`$.

### 3. Export caps: what the cap costs in energy

A cap $`c`$ on active export lets a plant of $`P_{inst} = P_{exp} / c`$ share an export limit $`P_{exp}`$. That
oversizing is plain arithmetic ($`1/c`$), not a power-flow result: with a 70 % cap, F1 could take
4.44 MW of PV behind its 3.11 MW $`Q(U)`$ limit and the GPZ busbar 30.77 MW behind
21.54 MW. What the hourly profile adds is the energy cost. PV profile: PVGIS 2023 at 52.1° N, 19.4° E
(1,043.1 kWh/kWp DC), 1,251.3 MWh per MW of AC capacity per year with DC/AC = 1.2, peak 1.000 pu
(inverter limit). Battery: 0.35 $`P_{inst}`$ for 2 h, 90 % round trip, charging only from output above the cap and
discharging into headroom below it.

| Export cap (% of $`P_{inst}`$) | Installed MW per MW of export | Curtailed PV energy | Hours above cap | Not delivered with battery | MWh per MW of export limit | Energy gain vs firm plant | With battery |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 % | 1.000 | 0.00 % | 0 h | 0.00 % | 1,251.3 | +0.0 % | +0.0 % |
| 90 % | 1.111 | 0.56 % | 145 h | 0.06 % | 1,382.6 | +10.5 % | +11.0 % |
| 80 % | 1.250 | 2.51 % | 366 h | 0.28 % | 1,524.9 | +21.9 % | +24.7 % |
| **70 %** | **1.429** | **6.53 %** | **632 h** | **1.62 %** | **1,670.9** | **+33.5 %** | **+40.5 %** |
| 60 % | 1.667 | 12.44 % | 863 h | 5.02 % | 1,826.1 | +45.9 % | +58.3 % |
| 50 % | 2.000 | 20.32 % | 1,103 h | 11.24 % | 1,994.1 | +59.4 % | +77.5 % |

- **A 70 % cap curtails 6.53 % of the PV energy (632 h/yr) and delivers 33.5 % more MWh
  through the same export limit than a firm plant** (installed MW +42.9 %). The battery cuts the energy
  not delivered to 1.62 % (round-trip losses included).
- **The weather year matters little, the profile shape a lot.** Over the 19 PVGIS years 2005-2023 the 70 % cap
  curtails 5.55-7.51 % of the energy (median 6.62 %,
  [`results/export_cap_by_pv_year.csv`](results/export_cap_by_pv_year.csv)). A tilted array with DC/AC = 1.2 spends
  many spring and summer hours near its inverter limit; an earlier synthetic profile (solar elevation times daily
  cloudiness) had few such hours (see Changes).
- **Hourly resolution understates curtailment.** Hourly means smooth out the short peaks of a cloudy day, so
  15-minute or finer data would show more energy above the cap; the figures are a lower bound in that respect.
- The trade-off steepens below 70 %: at 50 % the cap curtails 20.32 % of the energy.

![Export cap trade-off](docs/img/curtailment_tradeoff.png)

### 4. GPZ under `N-1` over a year

Hourly AC power flow (8,760 h) of the network with one 25 MVA transformer out, all new generation on the 15 kV
busbar with an export limit equal to the busbar hosting capacity (21.54 MW), existing busbar PV
(8 MW) following the PV profile and loads following the load profile:

| Scenario | New generation behind the 21.54 MW limit | Highest transformer S | Hours above 90 % of 25 MVA | Hours above 25 MVA | Energy exported | Energy not delivered |
|---|---|---:|---:|---:|---:|---:|
| A. Firm PV | 21.54 MW PV | 22.97 MVA | 6 h | 0 h | 26.95 GWh | 0.00 % |
| B. Capped PV | 30.77 MW PV, cap 70 % | 23.66 MVA | 44 h | 0 h | 35.99 GWh | 6.53 % |
| C. Cable pooling | 21.54 MW PV + 10.77 MW wind + 5.38 MW / 10.77 MWh battery | 23.47 MVA | 29 h | 0 h | 53.59 GWh | 0.53 % |

- **No scenario overloads the remaining transformer in any hour, but that is a property of the synthetic load
  profile.** The export limit was sized for the 4.75 MW minimum load with all PV at rated output; in the
  19 hours when the PVGIS output is at the inverter limit the modelled load is at least
  6.88 MW. A real substation with lower midday load on sunny days would get closer to, or over,
  the 25 MVA rating.
- **The same 21.54 MW connection carries 1.99 times the energy of the firm PV plant when wind is pooled
  behind it** (53.59 vs 26.95 GWh/yr); 1.29 % of
  the pooled energy would be spilled without the battery and 0.53 % with it (conversion losses
  included). These small figures rest on an assumption: the synthetic wind series is generated independently of PV
  (an AR(1) process with a winter maximum; hourly correlation with PV -0.061, 29 hours with
  both above 80 %). How often real wind and PV peak together at a site has to come from coincident measured or
  reanalysis data.
- The capped plant (B) pushes the transformer close to its limit more often (44 h above
  90 % vs 6 h for A) while exporting 33.5 % more energy.

![GPZ N-1 transformer loading duration curve and seasonal heatmap](docs/img/n1_transformer_loading.png)

## Network data

Conductor data at 20 °C per kilometre (catalogue values, to be verified against the supplier of a real project).
Overhead reactance and susceptance come from the conductor radius and an assumed 1.0 m geometric mean phase spacing;
overhead ampacity from the IEEE Std 738-2012 heat balance at 35 °C ambient, 0.6 m/s wind, 1,000 W/m² sun and the
80 °C continuous limit the manufacturer gives for AFL-6.

| Conductor | $`R`$ (Ω/km) | $`X`$ (Ω/km) | $`B`$ (µS/km) | $`I_{dd}`$ (A) | $`S`$ at 15 kV (MVA) | $`R/X`$ | Source |
|---|---:|---:|---:|---:|---:|---:|---|
| `AFL-6 120` | 0.2356 | 0.3203 | 3.61 | 400 | 10.38 | 0.74 | R, d: Tele-Fonika / Eltrim; X, B: geometry; I: IEEE 738 |
| `AFL-6 70` | 0.4324 | 0.3409 | 3.38 | 271 | 7.04 | 1.27 | R, d: Tele-Fonika / Eltrim; X, B: geometry; I: IEEE 738 |
| `AFL-6 50` | 0.5939 | 0.3512 | 3.27 | 222 | 5.76 | 1.69 | R, d: Tele-Fonika / Eltrim; X, B: geometry; I: IEEE 738 |
| `NA2XS(F)2Y 1x150/25` | 0.2060 | 0.1162 | 78.54 | 320 | 8.31 | 1.77 | NKT data sheet (I: in ground, trefoil) |
| `NA2XS(F)2Y 1x240/25` | 0.1250 | 0.1068 | 91.11 | 420 | 10.91 | 1.17 | NKT data sheet (I: in ground, trefoil) |

Sources: Tele-Fonika Kable, AFL catalogue sheet (PN-EN 50182), and Eltrim Kable, AFL-6 data sheet; NKT,
NA2XS(F)2Y (XUHAKXS) 12/20 kV data sheet (in-ground ratings for trefoil, 0.7 m depth, soil 1.0 K·m/W). The
110/15 kV transformers use typical 25 MVA values ($`u_k = 11.5\%`$, $`P_{cu} = 125\text{ kW}`$,
$`P_{fe} = 22\text{ kW}`$, $`\pm 9 \times 1.78\%`$ OLTC), modelled as a continuous tap that holds the busbar at its
set point. Feeder loads are assumed values (minimum and peak per bus).

## Verification

The polar Newton-Raphson `Ybus` solver (`src/grid_ncrfg/powerflow.py`) is checked against the closed-form solution
of a 2-bus line ($`R = 0.088\text{ pu}`$, $`X = 0.0926\text{ pu}`$, $`P_1 = 6.20\text{ MW}`$,
$`Q_1 = -2.04\text{ Mvar}`$, $`S_{base} = 10\text{ MVA}`$, $`V_0 = 1.000\text{ pu}`$):

| Quantity | Closed form | Newton-Raphson `Ybus` (5 iter) | Absolute error |
|---|---:|---:|---:|
| Receiving-end voltage magnitude $`\|V_1\|`$ (pu) | `1.0318964521` | `1.0318964521` | `0.00e+00` |
| Receiving-end voltage angle $`\theta_1`$ (rad) | `0.0730995442` | `0.0730995442` | `9.71e-17` |
| Series loss $`I^2 R`$ (MW) | `0.3520759372` | `0.3520759372` | `5.00e-16` |
| Active power balance $`P_{slack} + P_1 - P_{loss}`$ (MW) | `0` | `1.24e-14` | `1.24e-14` |
| Reactive power balance $`Q_{slack} + Q_1 - Q_{loss}`$ (Mvar) | `0` | `2.66e-15` | `2.66e-15` |

The test suite also checks that the $`Q(U)`$ equilibrium solved inside the Newton iteration matches an independent
outer fixed-point loop, that every reported hosting capacity is feasible and becomes infeasible 50 kW higher, the
battery energy balance, the direction of each sensitivity, and that this README is exactly the template filled from
`results/summary.json`.

## Method

### Nodal admittance matrix and polar Newton-Raphson AC power flow

Each 15 kV overhead or cable segment between buses $`i`$ and $`j`$ is a $`\pi`$ model with series impedance
$`Z_{ij} = R_{ij} + j X_{ij}`$ and shunt susceptance $`B_{ij}`$ in per unit on $`S_{base} = 10\text{ MVA}`$ and
$`U_{base} = 15\text{ kV}`$ ($`Z_{base} = 22.5\ \Omega`$). The 110/15.75 kV transformers carry an off-nominal tap
ratio $`t:1`$ on the HV side; `N-1` removes one of the two identical parallel units (series impedance doubles,
rating 25 MVA). For bus voltages $`V_i \angle \theta_i`$ and $`Y_{ik} = G_{ik} + j B_{ik}`$:

```math
\begin{aligned}
P_i(\theta, V) &= V_i \sum_{k=0}^{N-1} V_k \left( G_{ik}\cos\theta_{ik} + B_{ik}\sin\theta_{ik} \right) \\
Q_i(\theta, V) &= V_i \sum_{k=0}^{N-1} V_k \left( G_{ik}\sin\theta_{ik} - B_{ik}\cos\theta_{ik} \right)
\end{aligned}
```

where $`\theta_{ik} = \theta_i - \theta_k`$. The polar Jacobian $`H = \partial P / \partial \theta`$,
$`N = \partial P / \partial V`$, $`M = \partial Q / \partial \theta`$, $`L = \partial Q / \partial V`$ is assembled
analytically over the PQ buses:

```math
\begin{bmatrix} \Delta P \\ \Delta Q \end{bmatrix} =
\begin{bmatrix} H & N \\ M & L - \mathrm{diag}\left(\dfrac{\partial Q_{spec}}{\partial V}\right) \end{bmatrix}
\begin{bmatrix} \Delta \theta \\ \Delta V \end{bmatrix}, \qquad
\max\left(\|\Delta P\|_\infty, \|\Delta Q\|_\infty\right) < 10^{-11}\text{ pu}
```

The extra diagonal term is non-zero only at buses with a voltage-dependent reactive set point ($`Q(U)`$), so the
controller equilibrium is solved together with the power flow.

### Closed-form 2-bus benchmark

For a 2-bus line with slack voltage $`V_0 \angle 0`$ and injection $`S_1 = P_1 + j Q_1`$ through $`Z = R + j X`$,
eliminating $`\theta_1`$ gives a biquadratic equation in $`V_1^2`$:

```math
V_1^4 - \left[ V_0^2 + 2(R P_1 + X Q_1) \right] V_1^2 + (R^2 + X^2)(P_1^2 + Q_1^2) = 0
```

Linearising around $`V_1 \approx V_0 = 1\text{ pu}`$ gives $`\Delta U \approx R P_1 + X Q_1`$: absorbing
$`Q_1 = -0.33\,P_1`$ cancels $`0.33 / (R/X)`$ of the active voltage rise, about 25 % on F1
($`R/X = 1.33`$).

### Reactive power control modes

$`\cos\varphi(P)`$: $`\cos\varphi = 1`$ up to $`0.5\,P_n`$, then falling linearly with $`P`$ to 0.95 inductive at
$`P_n`$, $`Q = -P \tan(\arccos\cos\varphi(P))`$. $`Q(U)`$ droop at each plant bus (baseline settings):

```math
Q(U) =
\begin{cases}
+Q_{\max} & U \le 0.95\text{ pu} \\[1ex]
+Q_{\max}\,\dfrac{0.98 - U}{0.98 - 0.95} & 0.95\text{ pu} < U < 0.98\text{ pu} \\[2ex]
0 & 0.98\text{ pu} \le U \le 1.02\text{ pu} \\[2ex]
-Q_{\max}\,\dfrac{U - 1.02}{1.05 - 1.02} & 1.02\text{ pu} < U < 1.05\text{ pu} \\[1ex]
-Q_{\max} & U \ge 1.05\text{ pu}
\end{cases}
\qquad Q_{\max} = 0.33\,P_n
```

with $`Q_{\max}`$ reduced proportionally when available power is below $`0.1\,P_n`$. Both characteristics,
$`\cos\varphi(P)`$ and $`Q(U)`$, are defined in EN 50549-2 (generating plants connected to MV distribution
networks); NC RfG does not define $`\cos\varphi(P)`$. Their parameters here, the $`1.05\text{ pu}`$ planning limit
and the 50 % knee are study assumptions without a source in a Polish requirement or grid code; section 1a shows how
much the headline gains depend on them. Which article of Commission Regulation (EU) 2016/631 (NC RfG) applies depends
on the plant type. In Poland a power park module connected below 110 kV is type B from 0.2 MW and type C from 10 MW
(type D from 75 MW or at 110 kV and above; thresholds set by URE in 2018, to be verified). The feeder plants on F1
and F2 (2.30-6.31 MW, also 4.44 MW behind a 70 % cap) are type B: Art. 20(2)(a)
lets the system operator specify their reactive power capability. The F3 plant (10.77-11.41 MW) and the GPZ
busbar plants (19.59-30.77 MW) are type C: Art. 21(3)(b)-(d) add the reactive power capability
profiles and the voltage, reactive power and power factor control modes. The settings themselves come from the
Polish requirements of general application adopted under the regulation, the DSO grid code (IRiESD) and the
connection conditions of each plant; they change over time and must be verified for any real case.

### Hosting capacity, battery and profiles

- Hosting capacity: 18-step bisection on installed MW over the full AC power flow; feasible means every feeder bus
  $`\le 1.05\text{ pu}`$ and every feeder branch $`\le 100\%`$ of ampacity (GPZ: also the remaining transformer
  $`\le 25\text{ MVA}`$). The binding constraint is the one violated just above the reported value.
- Battery: hourly dispatch behind a shared export limit; charge from output above the limit, discharge into headroom
  below it, power, energy and $`\sqrt{0.9}`$ charge/discharge efficiency limits (`dispatch_export_limited_bess`).
- Profiles (`src/grid_ncrfg/profiles.py`): PV is the hourly PVGIS 5.3 output (PVGIS-SARAH3 radiation, ERA5
  temperature) at 52.1° N, 19.4° E for a fixed south-facing c-Si array at the PVGIS optimal 40° tilt with 14 % losses,
  2005-2023 (stored in `src/grid_ncrfg/data/`); the study year is 2023, the most recent complete year, laid on
  the 2026 calendar and converted to AC with DC/AC = 1.2. Synthetic and seeded: wind from an AR(1) Weibull wind speed,
  independent of PV, and a generic 3-12-25 m/s power curve scaled to 2,500 full-load hours (assumed, of the
  order of the Polish onshore fleet; to be verified); load from a seasonal and daily shape between 33 % and 100 % of
  peak.

## Limitations

- **Synthetic network, load and wind.** Feeder lengths, loads, the existing 8 MW of busbar PV and the
  load and wind profiles are assumptions; only conductor data and the PV series come from external sources. The PV
  series is one site and one array orientation; east-west or tracking arrays reach the inverter limit in fewer hours.
  The cable-pooling and `N-1` results depend on the synthetic wind and load (section 4).
- **Control settings.** The $`Q(U)`$ and $`\cos\varphi(P)`$ parameters are assumptions; the ranking of the two modes
  follows from them (section 1a).
- **Balanced positive-sequence steady state.** Unbalance, earth faults (Petersen coil compensation typical of Polish
  15 kV networks), harmonics and dynamics are not modelled.
- **No short-circuit or protection study, no 110 kV network.** Real connection studies also check fault levels
  against switchgear ratings, protection selectivity and the upstream 110 kV and transmission network.
- **Planning limits.** The voltage limit is a single $`1.05\text{ pu}`$ value at minimum load with the busbar at
  $`1.00\text{ pu}`$; DSOs use their own criteria, operating ranges and load assumptions, and section 1a shows that
  the absolute hosting capacities scale with them. Line resistances are the 20 °C catalogue values (at 50 °C the F1
  unity hosting capacity changes by -10.0 %) and cable ratings assume one installation condition.
- **Hourly resolution.** Curtailment, battery dispatch and transformer loading use hourly means.
- **Cable pooling and export caps.** The legal framework (cable pooling was added to the Polish Energy Law,
  *Prawo energetyczne*, in 2023; conditions of non-firm connection agreements) is not modelled and should be checked
  in the current law and DSO practice. The battery policy minimises spilled energy only; it does not trade.

## Data

| Data | Source | Terms |
|---|---|---|
| Hourly PV output 2005-2023, 52.1° N 19.4° E | [PVGIS 5.3](https://re.jrc.ec.europa.eu/pvg_tools/en/), European Commission, Joint Research Centre (PVGIS-SARAH3 radiation, ERA5 temperature) | © European Union; reuse with acknowledgement of the source (Commission Decision 2011/833/EU) |
| Conductor data | Tele-Fonika Kable, Eltrim Kable, NKT data sheets | catalogue values, see Network data |

## Reproduce

```bash
python -m venv .venv
.venv/Scripts/pip install -e ".[dev]"          # Linux/macOS: .venv/bin/pip
pytest -q                                      # offline tests
python -m grid_ncrfg verify                    # 2-bus closed form vs Newton-Raphson Ybus
python -m grid_ncrfg run                       # results/, docs/ dashboard and this README (a few minutes)
```

Repository layout:

```
src/grid_ncrfg/
  network.py     GPZ 110/15 kV substation, AFL-6 / NA2XS(F)2Y line data, 4 radial feeders, Ybus builder
  powerflow.py   polar Newton-Raphson AC power flow (with optional Q(U) buses) and 2-bus closed form
  ncrfg.py       cos-phi(P) and Q(U) control laws, feeder plant power flow
  profiles.py    8,760-hour PV (PVGIS), synthetic wind and MV load profiles
  hosting.py     hosting capacity search and sensitivity, export-cap trade-off, battery dispatch, GPZ N-1 time series
  pipeline.py    end-to-end runner, Matplotlib charts, static Plotly dashboard generator
  readme.py      renders README.md from results/summary.json and readme_template.md
  cli.py         command-line entry point
tests/           pytest suite (invariants and output consistency)
results/         CSV and JSON study outputs
docs/            GitHub Pages dashboard and figures
```

## Changes

- 2026-12-03: added the sensitivity of the F1 hosting capacity (section 1a) and stated that the closeness of
  $`Q(U)`$ and $`\cos\varphi(P)`$ follows from the $`Q(U)`$ saturation sitting at the voltage limit. The reactive
  comparison is now led by the plant at the $`Q(U)`$ hosting capacity (3.11 MW), where control is needed; the
  earlier README quoted only the 2.30 MW plant, where it is not (71.0 % / 80.5 % reductions,
  against 24.3 % / 33.1 % now). The cable-pooling and `N-1` statements now name the synthetic wind and
  load assumptions behind them, the conductor-temperature effect is quantified, and this README is rendered from
  `results/summary.json` by the pipeline.
- 2026-10-31: the PV profile is now the hourly PVGIS series instead of a synthetic one (solar elevation times
  random daily cloudiness, scaled to the PVGIS annual yield). The synthetic shape had too few hours near the inverter
  limit: a 70 % export cap curtailed 1.78 % of the energy (238 h) with it, against 6.53 % (632 h)
  with PVGIS 2023. The reactive-energy, export-cap and `N-1` results changed accordingly; the hosting
  capacities do not depend on the profile. The NC RfG reference now distinguishes type B (Art. 20) and type C
  (Art. 21) plants.

MIT licence.
