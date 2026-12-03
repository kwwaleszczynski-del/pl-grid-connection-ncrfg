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
<<gpz_existing>> MW of existing busbar PV at full output. Capacities are rounded down to 10 kW.

| Location | Topology | 1. $`\cos\varphi = 1`$ | 2. $`\cos\varphi(P)`$, 0.95 ind at $`P_n`$ | 3. $`Q(U)`$ droop | Binding constraint |
|---|---|---:|---:|---:|---|
<<hosting_rows>>

- **With this study's control settings, reactive control lifts the long overhead feeder by <<f1_cos_gain>> %
  ($`\cos\varphi(P)`$) and <<f1_qu_gain>> % ($`Q(U)`$), from <<f1_unc>> MW to <<f1_cos>> MW and <<f1_qu>> MW.** F1
  ($`R = <<f1_r>>\ \Omega`$, $`X = <<f1_x>>\ \Omega`$) is voltage-limited; absorbing reactive power through $`X`$
  offsets part of the $`P R`$ voltage rise. The settings (maximum $`Q`$, deadband, saturation voltage, the 50 % knee
  of $`\cos\varphi(P)`$) are assumptions without a source in the Polish requirements of general application or a
  DSO grid code, and the two percentages move with them (section 1a).
- **The two modes end up close by construction, not because they are equally good.** The $`Q(U)`$ characteristic
  saturates at $`1.05\text{ pu}`$, the same value as the voltage limit, so at its hosting capacity the $`Q(U)`$ plant
  absorbs its full $`Q_{\max} = 0.33\,P_n`$ at the PCC bus (<<qu_share_base>> of $`Q_{\max}`$), which is what
  $`\cos\varphi(P)`$ absorbs at rated output ($`\tan(\arccos 0.95) = <<tan_095>>`$). The remaining
  <<f1_cos_qu_gap_kw>> kW gap comes from the upstream plant bus, where $`Q(U)`$ sees a lower voltage. Whether
  $`Q(U)`$ comes out ahead, level or behind is decided by where its curve sits relative to the limit.
- **On the cable feeder reactive absorption costs capacity.** F3 is thermally limited (PCC voltage only
  <<f3_v_unc>> pu at full ampacity). $`\cos\varphi(P)`$ adds <<f3_q_cos>> Mvar of reactive current and lowers the
  capacity by <<f3_cos_change>> %, while $`Q(U)`$ absorbs <<f3_q_qu>> Mvar and costs <<f3_qu_change>> %.
- **Modern Al XLPE cables do not have a low $`R/X`$.** With catalogue data the F3 cable has $`R/X = <<f3_rx>>`$; it
  hosts more than F1 because its resistance is <<f1_f3_r_ratio>> times smaller, not because of the ratio.
- **At the regulated GPZ busbar $`Q(U)`$ stays idle** (the OLTC holds the voltage inside the deadband), so it matches
  unity power factor at <<gpz_qu>> MW. $`\cos\varphi(P)`$ absorbs <<gpz_q_cos>> Mvar that the remaining 25 MVA
  transformer must also carry, which lowers the busbar capacity by <<gpz_cos_change>> %.

![Hosting capacity and F1 voltage profile](docs/img/hosting_capacity.png)

### 1a. Sensitivity of the Feeder F1 hosting capacity

Each row changes one assumption of section 1 (same network, `N-1`, minimum load). The last column is the reactive
power of the $`Q(U)`$ plant at its PCC bus at its hosting capacity, as a share of that bus's $`Q_{\max}`$
([`results/hosting_sensitivity.csv`](results/hosting_sensitivity.csv)).

| Assumption | Case | 1. $`\cos\varphi = 1`$ | 2. $`\cos\varphi(P)`$ | 3. $`Q(U)`$ | $`Q(U)`$ share of $`Q_{\max}`$ at its limit |
|---|---|---:|---:|---:|---:|
<<sensitivity_rows>>

- **$`Q(U)`$ curve.** Moving the saturation to $`1.08\text{ pu}`$ leaves the plant at <<s_sat108_share>> of
  $`Q_{\max}`$ when the PCC reaches $`1.05\text{ pu}`$, and the $`Q(U)`$ gain falls to <<s_sat108_gain>> %
  (<<s_sat108_qu>> MW). A deadband reaching up to the limit ($`0.95`$-$`1.05\text{ pu}`$) means $`Q(U)`$ never acts
  before the limit and hosts the same <<s_db105_qu>> MW as unity power factor. A larger $`Q_{\max} = 0.48\,P_n`$
  ($`\cos\varphi = 0.90`$) gives <<s_qmax_gain>> % (<<s_qmax_qu>> MW) but needs an inverter rated for
  <<s_qmax_s>> $`P_n`$ of apparent power. $`\cos\varphi(P)`$ does not depend on these settings.
- **Voltage limit.** With a limit of $`1.03\text{ pu}`$ the unity hosting capacity drops to <<s_v103_unc>> MW;
  $`\cos\varphi(P)`$ keeps <<s_v103_cos_gain>> % but $`Q(U)`$ only <<s_v103_qu_gain>> %, because its curve reaches
  <<s_v103_share>> of $`Q_{\max}`$ at $`1.03\text{ pu}`$ (<<s_v104_share>> at $`1.04\text{ pu}`$). DSO planning
  criteria for the voltage change caused by generation can be stricter than the full $`+5\%`$ band used here; the
  applicable criterion is set in the IRiESD of the DSO and the connection conditions and must be verified.
- **Busbar set point.** If the OLTC holds the busbar at $`1.02`$ or $`1.03\text{ pu}`$ instead of $`1.00`$, less of the
  band is left for generation: unity hosting capacity <<s_b102_unc>> MW (<<s_b102_change>>) and <<s_b103_unc>> MW
  (<<s_b103_change>>). The relative gain of $`Q(U)`$ stays similar (<<s_b_gains>>) because its saturation still
  coincides with the limit.
- **Conductor temperature.** With line resistance at 50 °C instead of the 20 °C catalogue value the hosting capacity
  changes by <<s_r50_changes>> (unity / $`\cos\varphi(P)`$ / $`Q(U)`$): the 20 °C resistance overstates the
  voltage-limited hosting capacity by about a tenth.

### 2. Annual reactive energy and losses: $`Q(U)`$ deadband vs $`\cos\varphi(P)`$

Hourly AC power flow over all <<gen_hours>> generating hours of the PVGIS year for a PV plant on Feeder F1, both GPZ
transformers in service, load following the hourly load profile, at two plant sizes: the $`Q(U)`$ hosting capacity
(<<rq_p>> MW), where unity power factor would breach the voltage limit, and the unity-power-factor hosting capacity
(<<ru_p>> MW), where no control is needed. Extra losses are the feeder $`I^2 R`$ losses minus those at
$`\cos\varphi = 1`$ in the same hour.

| Plant | Control regime | Hours with a feeder bus above 1.05 pu | Hours absorbing Q | Reactive energy absorbed | Extra feeder losses | Highest PCC voltage |
|---|---|---:|---:|---:|---:|---:|
<<reactive_rows>>

- **Where control is needed (<<rq_p>> MW, unity power factor above 1.05 pu in <<rq_over_unc>> hours), $`Q(U)`$
  absorbs <<rq_q_red>> % less reactive energy than $`\cos\varphi(P)`$ (<<rq_q_qu>> vs <<rq_q_cos>> Mvarh) and causes
  <<rq_l_red>> % less extra line loss (<<rq_l_qu>> vs <<rq_l_cos>> MWh/yr).** $`Q(U)`$ absorbs in
  <<rq_hours_q_qu>> hours, whenever the PCC voltage is above the deadband, mostly well below its maximum;
  $`\cos\varphi(P)`$ absorbs in <<rq_hours_q_cos>> hours, whenever output exceeds 50 % of $`P_n`$, at a rate set by
  output alone.
- At <<ru_p>> MW the highest PCC voltage at unity power factor is <<ru_vmax_unc>> pu (<<ru_over_unc>> hours above
  1.05 pu), so neither mode is needed; $`Q(U)`$ then absorbs <<ru_q_red>> % less reactive energy and causes
  <<ru_l_red>> % less extra loss. That larger reduction measures how wasteful $`\cos\varphi(P)`$ is on a plant that
  needs no control, not the advantage of $`Q(U)`$ where control matters.
- In absolute terms the extra losses are small (<<rq_l_cos>> MWh/yr against <<rq_energy>> MWh of annual PV output
  at <<rq_p>> MW); the larger difference is the reactive energy the DSO network has to supply.

![Sunniest May-June week voltage and Q(U) profile](docs/img/voltage_qu_profile.png)

The figure shows <<week_label>> (the sunniest May-June week of the PVGIS year) for a <<week_p>> MW plant on F1, its
$`Q(U)`$ hosting capacity: the highest PCC voltage is <<week_v_unc>> pu at unity power factor, <<week_v_cos>> pu
with $`\cos\varphi(P)`$ and <<week_v_qu>> pu with $`Q(U)`$.

### 3. Export caps: what the cap costs in energy

A cap $`c`$ on active export lets a plant of $`P_{inst} = P_{exp} / c`$ share an export limit $`P_{exp}`$. That
oversizing is plain arithmetic ($`1/c`$), not a power-flow result: with a <<cap>> % cap, F1 could take
<<f1_qu_capped>> MW of PV behind its <<f1_qu>> MW $`Q(U)`$ limit and the GPZ busbar <<gpz_capped>> MW behind
<<gpz_unc>> MW. What the hourly profile adds is the energy cost. PV profile: PVGIS <<pv_year>> at 52.1° N, 19.4° E
(<<pv_dc_yield>> kWh/kWp DC), <<pv_flh>> MWh per MW of AC capacity per year with DC/AC = 1.2, peak <<pv_peak>> pu
(inverter limit). Battery: 0.35 $`P_{inst}`$ for 2 h, 90 % round trip, charging only from output above the cap and
discharging into headroom below it.

| Export cap (% of $`P_{inst}`$) | Installed MW per MW of export | Curtailed PV energy | Hours above cap | Not delivered with battery | MWh per MW of export limit | Energy gain vs firm plant | With battery |
|---:|---:|---:|---:|---:|---:|---:|---:|
<<curtailment_rows>>

- **A <<cap>> % cap curtails <<hl_curt>> % of the PV energy (<<hl_hours>> h/yr) and delivers <<hl_gain>> % more MWh
  through the same export limit than a firm plant** (installed MW +<<hl_mw_gain>> %). The battery cuts the energy
  not delivered to <<hl_bess>> % (round-trip losses included).
- **The weather year matters little, the profile shape a lot.** Over the 19 PVGIS years 2005-2023 the <<cap>> % cap
  curtails <<curt_min>>-<<curt_max>> % of the energy (median <<curt_med>> %,
  [`results/export_cap_by_pv_year.csv`](results/export_cap_by_pv_year.csv)). A tilted array with DC/AC = 1.2 spends
  many spring and summer hours near its inverter limit; an earlier synthetic profile (solar elevation times daily
  cloudiness) had few such hours (see Changes).
- **Hourly resolution understates curtailment.** Hourly means smooth out the short peaks of a cloudy day, so
  15-minute or finer data would show more energy above the cap; the figures are a lower bound in that respect.
- The trade-off steepens below 70 %: at 50 % the cap curtails <<curt_50>> % of the energy.

![Export cap trade-off](docs/img/curtailment_tradeoff.png)

### 4. GPZ under `N-1` over a year

Hourly AC power flow (8,760 h) of the network with one 25 MVA transformer out, all new generation on the 15 kV
busbar with an export limit equal to the busbar hosting capacity (<<n_firm>> MW), existing busbar PV
(<<n_existing>> MW) following the PV profile and loads following the load profile:

| Scenario | New generation behind the <<n_firm>> MW limit | Highest transformer S | Hours above 90 % of 25 MVA | Hours above 25 MVA | Energy exported | Energy not delivered |
|---|---|---:|---:|---:|---:|---:|
| A. Firm PV | <<n_firm>> MW PV | <<n_max_s_firm_pv_mva>> MVA | <<n_hours_above_90pct_firm_pv>> h | <<n_hours_over_limit_firm_pv>> h | <<n_export_gwh_firm_pv>> GWh | 0.00 % |
| B. Capped PV | <<n_capped_mw>> MW PV, cap <<n_cap_pct>> % | <<n_max_s_capped_pv_mva>> MVA | <<n_hours_above_90pct_capped_pv>> h | <<n_hours_over_limit_capped_pv>> h | <<n_export_gwh_capped_pv>> GWh | <<n_capped_curtailed_pct>> % |
| C. Cable pooling | <<n_pool_pv>> MW PV + <<n_pool_wind>> MW wind + <<n_pool_bess_mw>> MW / <<n_pool_bess_mwh>> MWh battery | <<n_max_s_pooling_bess_mva>> MVA | <<n_hours_above_90pct_pooling_bess>> h | <<n_hours_over_limit_pooling_bess>> h | <<n_export_gwh_pooling_bess>> GWh | <<n_pooling_lost_bess_pct>> % |

- **No scenario overloads the remaining transformer in any hour, but that is a property of the synthetic load
  profile.** The export limit was sized for the <<min_load>> MW minimum load with all PV at rated output; in the
  <<hours_pv_limit>> hours when the PVGIS output is at the inverter limit the modelled load is at least
  <<min_load_at_pv_limit>> MW. A real substation with lower midday load on sunny days would get closer to, or over,
  the 25 MVA rating.
- **The same <<n_firm>> MW connection carries <<n_ratio>> times the energy of the firm PV plant when wind is pooled
  behind it** (<<n_export_gwh_pooling_bess>> vs <<n_export_gwh_firm_pv>> GWh/yr); <<n_pooling_spilled_nobess_pct>> % of
  the pooled energy would be spilled without the battery and <<n_pooling_lost_bess_pct>> % with it (conversion losses
  included). These small figures rest on an assumption: the synthetic wind series is generated independently of PV
  (an AR(1) process with a winter maximum; hourly correlation with PV <<pv_wind_corr>>, <<hours_pv_wind_80>> hours with
  both above 80 %). How often real wind and PV peak together at a site has to come from coincident measured or
  reanalysis data.
- The capped plant (B) pushes the transformer close to its limit more often (<<n_hours_above_90pct_capped_pv>> h above
  90 % vs <<n_hours_above_90pct_firm_pv>> h for A) while exporting <<n_capped_more>> % more energy.

![GPZ N-1 transformer loading duration curve and seasonal heatmap](docs/img/n1_transformer_loading.png)

## Network data

Conductor data at 20 °C per kilometre (catalogue values, to be verified against the supplier of a real project).
Overhead reactance and susceptance come from the conductor radius and an assumed 1.0 m geometric mean phase spacing;
overhead ampacity from the IEEE Std 738-2012 heat balance at 35 °C ambient, 0.6 m/s wind, 1,000 W/m² sun and the
80 °C continuous limit the manufacturer gives for AFL-6.

| Conductor | $`R`$ (Ω/km) | $`X`$ (Ω/km) | $`B`$ (µS/km) | $`I_{dd}`$ (A) | $`S`$ at 15 kV (MVA) | $`R/X`$ | Source |
|---|---:|---:|---:|---:|---:|---:|---|
<<line_type_rows>>

Sources: Tele-Fonika Kable, AFL catalogue sheet (PN-EN 50182), and Eltrim Kable, AFL-6 data sheet; NKT,
NA2XS(F)2Y (XUHAKXS) 12/20 kV data sheet (in-ground ratings for trefoil, 0.7 m depth, soil 1.0 K·m/W). The
110/15 kV transformers use typical 25 MVA values ($`u_k = 11.5\%`$, $`P_{cu} = 125\text{ kW}`$,
$`P_{fe} = 22\text{ kW}`$, $`\pm 9 \times 1.78\%`$ OLTC), modelled as a continuous tap that holds the busbar at its
set point. Feeder loads are assumed values (minimum and peak per bus).

## Verification

The polar Newton-Raphson `Ybus` solver (`src/grid_ncrfg/powerflow.py`) is checked against the closed-form solution
of a 2-bus line ($`R = <<v_r>>\text{ pu}`$, $`X = <<v_x>>\text{ pu}`$, $`P_1 = <<v_p1>>\text{ MW}`$,
$`Q_1 = <<v_q1>>\text{ Mvar}`$, $`S_{base} = 10\text{ MVA}`$, $`V_0 = <<v_v0>>\text{ pu}`$):

| Quantity | Closed form | Newton-Raphson `Ybus` (<<v_iter>> iter) | Absolute error |
|---|---:|---:|---:|
| Receiving-end voltage magnitude $`\|V_1\|`$ (pu) | `<<v_v1_ex>>` | `<<v_v1_nr>>` | `<<v_v_err>>` |
| Receiving-end voltage angle $`\theta_1`$ (rad) | `<<v_th_ex>>` | `<<v_th_nr>>` | `<<v_th_err>>` |
| Series loss $`I^2 R`$ (MW) | `<<v_pl_ex>>` | `<<v_pl_nr>>` | `<<v_pl_err>>` |
| Active power balance $`P_{slack} + P_1 - P_{loss}`$ (MW) | `0` | `<<v_pb_err>>` | `<<v_pb_err>>` |
| Reactive power balance $`Q_{slack} + Q_1 - Q_{loss}`$ (Mvar) | `0` | `<<v_qb_err>>` | `<<v_qb_err>>` |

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
$`Q_1 = -0.33\,P_1`$ cancels $`0.33 / (R/X)`$ of the active voltage rise, about <<qu_cancel_pct>> % on F1
($`R/X = <<f1_rx>>`$).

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
and F2 (<<typeb_lo>>-<<typeb_hi>> MW, also <<f1_qu_capped>> MW behind a <<cap>> % cap) are type B: Art. 20(2)(a)
lets the system operator specify their reactive power capability. The F3 plant (<<f3_lo>>-<<f3_hi>> MW) and the GPZ
busbar plants (<<gpz_lo>>-<<gpz_capped>> MW) are type C: Art. 21(3)(b)-(d) add the reactive power capability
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
  2005-2023 (stored in `src/grid_ncrfg/data/`); the study year is <<pv_year>>, the most recent complete year, laid on
  the 2026 calendar and converted to AC with DC/AC = 1.2. Synthetic and seeded: wind from an AR(1) Weibull wind speed,
  independent of PV, and a generic 3-12-25 m/s power curve scaled to <<wind_flh>> full-load hours (assumed, of the
  order of the Polish onshore fleet; to be verified); load from a seasonal and daily shape between 33 % and 100 % of
  peak.

## Limitations

- **Synthetic network, load and wind.** Feeder lengths, loads, the existing <<gpz_existing>> MW of busbar PV and the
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
  unity hosting capacity changes by <<s_r50_change_unc>>) and cable ratings assume one installation condition.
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
  comparison is now led by the plant at the $`Q(U)`$ hosting capacity (<<rq_p>> MW), where control is needed; the
  earlier README quoted only the <<ru_p>> MW plant, where it is not (<<ru_q_red>> % / <<ru_l_red>> % reductions,
  against <<rq_q_red>> % / <<rq_l_red>> % now). The cable-pooling and `N-1` statements now name the synthetic wind and
  load assumptions behind them, the conductor-temperature effect is quantified, and this README is rendered from
  `results/summary.json` by the pipeline.
- 2026-10-31: the PV profile is now the hourly PVGIS series instead of a synthetic one (solar elevation times
  random daily cloudiness, scaled to the PVGIS annual yield). The synthetic shape had too few hours near the inverter
  limit: a 70 % export cap curtailed 1.78 % of the energy (238 h) with it, against <<hl_curt>> % (<<hl_hours>> h)
  with PVGIS <<pv_year>>. The reactive-energy, export-cap and `N-1` results changed accordingly; the hosting
  capacities do not depend on the profile. The NC RfG reference now distinguishes type B (Art. 20) and type C
  (Art. 21) plants.

MIT licence.
