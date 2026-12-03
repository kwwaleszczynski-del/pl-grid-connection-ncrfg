"""Render README.md from the pipeline summary, so every number in it is a pipeline output.

The prose lives in readme_template.md; each <<name>> token is replaced by a value formatted here from the
summary dict that run_full_pipeline writes to results/summary.json.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

TEMPLATE_FILE = Path(__file__).with_name("readme_template.md")


def _pct(x: float, d: int = 1) -> str:
    return f"{x:+.{d}f} %"


def _hosting_rows(S: dict) -> str:
    hc = {(r["feeder"], r["regime"]): r for r in S["hosting_table"]}
    fd = {r["code"]: r for r in S["network"]["feeders"]}
    topo = {
        "F1": ("**Feeder F1**", f"{fd['F1']['length_km']} km overhead `AFL-6 120/70/50`"),
        "F2": ("**Feeder F2**", f"{fd['F2']['length_km']} km `NA2XS(F)2Y 1x150` + `AFL-6 70`"),
        "F3": ("**Feeder F3**", f"{fd['F3']['length_km']} km cable `NA2XS(F)2Y 1x240`"),
    }
    rows = []
    for loc in ["F1", "F2", "F3", "GPZ_N1"]:
        base = hc[(loc, "uncontrolled")]["hosting_capacity_mw"]
        cells = []
        for rc in ["cos_phi_p", "qu_droop"]:
            v = hc[(loc, rc)]["hosting_capacity_mw"]
            cells.append(f"{v:.2f} MW ({_pct(100.0 * (v / base - 1.0))})")
        if loc == "GPZ_N1":
            name = "**GPZ 15 kV busbar**"
            desc = f"`N-1`: 1 x 25 MVA in service, {S['headline']['gpz_existing_gen_mw']:.0f} MW existing PV"
        else:
            name, desc = topo[loc]
            desc += f", $`R/X = {fd[loc]['rx_ratio']:.2f}`$"
        rows.append(f"| {name} | {desc} | {base:.2f} MW | {cells[0]} | {cells[1]} | "
                    f"{hc[(loc, 'uncontrolled')]['binding_constraint']} |")
    return "\n".join(rows)


def _sensitivity_rows(S: dict) -> str:
    rows = []
    for r in S["hosting_sensitivity"]:
        bold = "**" if r["case"] == "baseline" else ""
        rows.append(
            f"| {bold}{r['group']}{bold} | {r['description']} | {r['uncontrolled_mw']:.2f} MW | "
            f"{r['cos_phi_p_mw']:.2f} MW ({_pct(r['cos_phi_p_gain_pct'])}) | "
            f"{r['qu_droop_mw']:.2f} MW ({_pct(r['qu_droop_gain_pct'])}) | {r['qu_q_share_at_hc']:.2f} |"
        )
    return "\n".join(rows)


def _reactive_rows(S: dict) -> str:
    rows = []
    for key, label in [("at_qu_hc", "Q(U) hosting capacity"), ("at_unity_hc", "unity-power-factor hosting capacity")]:
        R = S["reactive_loss_comparison"][key]
        p = f"{R['p_inst_mw']:.2f} MW ({label})"
        rows.append(f"| {p} | $`\\cos\\varphi = 1`$ | {R['hours_over_limit_uncontrolled']:,} h | 0 h | 0.0 Mvarh | - | "
                    f"{R['v_pcc_max_uncontrolled_pu']:.4f} pu |")
        rows.append(f"| {p} | $`\\cos\\varphi(P)`$ | {R['hours_over_limit_cosphi']:,} h | {R['q_hours_cosphi']:,} h | "
                    f"{R['q_absorbed_cosphi_mvarh']:,.1f} Mvarh | {R['extra_loss_cosphi_mwh']:.2f} MWh/yr | "
                    f"{R['v_pcc_max_cosphi_pu']:.4f} pu |")
        rows.append(f"| {p} | $`Q(U)`$ | {R['hours_over_limit_qu']:,} h | {R['q_hours_qu']:,} h | "
                    f"{R['q_absorbed_qu_mvarh']:,.1f} Mvarh | {R['extra_loss_qu_mwh']:.2f} MWh/yr | "
                    f"{R['v_pcc_max_qu_pu']:.4f} pu |")
    return "\n".join(rows)


def _curtailment_rows(S: dict) -> str:
    cu = {r["export_cap_pct"]: r for r in S["curtailment"]}
    rows = []
    for cap in [100, 90, 80, 70, 60, 50]:
        r = cu[cap]
        b = "**" if cap == S["headline"]["highlight_cap_pct"] else ""
        rows.append(
            f"| {b}{cap} %{b} | {b}{r['installed_per_export_mw']:.3f}{b} | {b}{r['curtailed_energy_pct']:.2f} %{b} | "
            f"{b}{r['curtailed_hours_per_yr']:,} h{b} | {b}{r['bess_lost_energy_pct']:.2f} %{b} | "
            f"{b}{r['annual_export_mwh_per_mw_grid']:,.1f}{b} | {b}+{r['energy_gain_vs_firm_pct']:.1f} %{b} | "
            f"{b}+{r['bess_energy_gain_vs_firm_pct']:.1f} %{b} |"
        )
    return "\n".join(rows)


def _line_type_rows(S: dict) -> str:
    src = {
        "AFL": "R, d: Tele-Fonika / Eltrim; X, B: geometry; I: IEEE 738",
        "NA2": "NKT data sheet (I: in ground, trefoil)",
    }
    return "\n".join(
        f"| `{r['code']}` | {r['r_ohm_per_km']:.4f} | {r['x_ohm_per_km']:.4f} | {r['b_us_per_km']:.2f} | "
        f"{r['i_dd_a']:.0f} | {r['s_thermal_mva']:.2f} | {r['rx_ratio']:.2f} | {src[r['code'][:3]]} |"
        for r in S["network"]["line_types"]
    )


def readme_values(S: dict) -> dict[str, str]:
    """All <<name>> values of the README template, formatted from the summary."""
    H = S["headline"]
    N = S["n1_study"]
    V = S["verification"]
    RQ = S["reactive_loss_comparison"]["at_qu_hc"]
    RU = S["reactive_loss_comparison"]["at_unity_hc"]
    fd = {r["code"]: r for r in S["network"]["feeders"]}
    hc = {(r["feeder"], r["regime"]): r for r in S["hosting_table"]}
    sens = {r["case"]: r for r in S["hosting_sensitivity"]}
    cu = {r["export_cap_pct"]: r for r in S["curtailment"]}
    wk = S["week_trace"]
    cap = H["highlight_cap_pct"]
    hl = cu[cap]
    base = sens["baseline"]
    gpz_unc = H["gpz_n1_uncontrolled_mw"]

    def mw(f: str, r: str) -> str:
        return f"{hc[(f, r)]['hosting_capacity_mw']:.2f}"

    def change(case: str, rc: str = "uncontrolled") -> str:
        return f"{100.0 * (sens[case][f'{rc}_mw'] / base[f'{rc}_mw'] - 1.0):+.1f} %"

    v: dict[str, str] = {
        "hosting_rows": _hosting_rows(S),
        "sensitivity_rows": _sensitivity_rows(S),
        "reactive_rows": _reactive_rows(S),
        "curtailment_rows": _curtailment_rows(S),
        "line_type_rows": _line_type_rows(S),
        "gpz_existing": f"{H['gpz_existing_gen_mw']:.0f}",
        "f1_unc": mw("F1", "uncontrolled"), "f1_cos": mw("F1", "cos_phi_p"), "f1_qu": mw("F1", "qu_droop"),
        "f1_cos_gain": f"{H['f1_cosphi_gain_pct']:.1f}", "f1_qu_gain": f"{H['f1_qu_gain_pct']:.1f}",
        "f1_r": f"{fd['F1']['r_ohm']:.2f}", "f1_x": f"{fd['F1']['x_ohm']:.2f}", "f1_rx": f"{fd['F1']['rx_ratio']:.2f}",
        "f3_rx": f"{fd['F3']['rx_ratio']:.2f}", "f1_f3_r_ratio": f"{fd['F1']['r_ohm'] / fd['F3']['r_ohm']:.1f}",
        "qu_share_base": f"{base['qu_q_share_at_hc']:.2f}",
        "tan_095": f"{np.tan(np.arccos(0.95)):.3f}",
        "f1_cos_qu_gap_kw": f"{1000.0 * abs(float(mw('F1', 'cos_phi_p')) - float(mw('F1', 'qu_droop'))):.0f}",
        "f3_v_unc": f"{hc[('F3', 'uncontrolled')]['v_pcc_pu']:.4f}",
        "f3_q_cos": f"{abs(hc[('F3', 'cos_phi_p')]['q_net_mvar']):.2f}",
        "f3_q_qu": f"{abs(hc[('F3', 'qu_droop')]['q_net_mvar']):.2f}",
        "f3_cos_change": f"{abs(H['f3_cosphi_change_pct']):.1f}", "f3_qu_change": f"{abs(H['f3_qu_change_pct']):.1f}",
        "gpz_qu": mw("GPZ_N1", "qu_droop"), "gpz_q_cos": f"{abs(hc[('GPZ_N1', 'cos_phi_p')]['q_net_mvar']):.2f}",
        "gpz_cos_change": f"{abs(100.0 * (hc[('GPZ_N1', 'cos_phi_p')]['hosting_capacity_mw'] / gpz_unc - 1.0)):.1f}",
        # Sensitivity
        "s_sat108_qu": f"{sens['qu_sat_108']['qu_droop_mw']:.2f}",
        "s_sat108_gain": f"{sens['qu_sat_108']['qu_droop_gain_pct']:.1f}",
        "s_sat108_share": f"{sens['qu_sat_108']['qu_q_share_at_hc']:.2f}",
        "s_db105_qu": f"{sens['qu_db_095_105']['qu_droop_mw']:.2f}",
        "s_qmax_qu": f"{sens['qu_qmax_048']['qu_droop_mw']:.2f}",
        "s_qmax_gain": f"{sens['qu_qmax_048']['qu_droop_gain_pct']:.1f}",
        "s_qmax_s": f"{np.hypot(1.0, sens['qu_qmax_048']['qu_q_max_ratio']):.2f}",
        "s_v103_unc": f"{sens['vmax_103']['uncontrolled_mw']:.2f}",
        "s_v103_cos_gain": f"{sens['vmax_103']['cos_phi_p_gain_pct']:.1f}",
        "s_v103_qu_gain": f"{sens['vmax_103']['qu_droop_gain_pct']:.1f}",
        "s_v103_share": f"{sens['vmax_103']['qu_q_share_at_hc']:.2f}",
        "s_v104_share": f"{sens['vmax_104']['qu_q_share_at_hc']:.2f}",
        "s_b102_unc": f"{sens['busbar_102']['uncontrolled_mw']:.2f}",
        "s_b103_unc": f"{sens['busbar_103']['uncontrolled_mw']:.2f}",
        "s_b102_change": change("busbar_102"), "s_b103_change": change("busbar_103"),
        "s_b_gains": ", ".join(f"{sens[c]['qu_droop_gain_pct']:+.1f} %" for c in ["busbar_102", "busbar_103"]),
        "s_r50_unc": f"{sens['r_50c']['uncontrolled_mw']:.2f}",
        "s_r50_changes": " / ".join(change("r_50c", rc) for rc in ["uncontrolled", "cos_phi_p", "qu_droop"]),
        "s_r50_change_unc": change("r_50c"),
        # Reactive study
        "gen_hours": f"{RQ['generating_hours']:,}",
        "rq_p": f"{RQ['p_inst_mw']:.2f}", "ru_p": f"{RU['p_inst_mw']:.2f}",
        "rq_over_unc": f"{RQ['hours_over_limit_uncontrolled']:,}",
        "ru_over_unc": f"{RU['hours_over_limit_uncontrolled']:,}",
        "rq_vmax_unc": f"{RQ['v_pcc_max_uncontrolled_pu']:.4f}",
        "ru_vmax_unc": f"{RU['v_pcc_max_uncontrolled_pu']:.4f}",
        "rq_q_red": f"{RQ['q_reduction_pct']:.1f}", "rq_l_red": f"{RQ['extra_loss_reduction_pct']:.1f}",
        "ru_q_red": f"{RU['q_reduction_pct']:.1f}", "ru_l_red": f"{RU['extra_loss_reduction_pct']:.1f}",
        "rq_q_cos": f"{RQ['q_absorbed_cosphi_mvarh']:,.1f}", "rq_q_qu": f"{RQ['q_absorbed_qu_mvarh']:,.1f}",
        "rq_l_cos": f"{RQ['extra_loss_cosphi_mwh']:.2f}", "rq_l_qu": f"{RQ['extra_loss_qu_mwh']:.2f}",
        "rq_energy": f"{RQ['energy_mwh']:,.0f}",
        "rq_hours_q_cos": f"{RQ['q_hours_cosphi']:,}", "rq_hours_q_qu": f"{RQ['q_hours_qu']:,}",
        "week_label": wk["label"], "week_p": f"{wk['p_inst_mw']:.2f}",
        "week_v_unc": f"{max(wk['modes']['uncontrolled']['v_pcc_pu']):.4f}",
        "week_v_cos": f"{max(wk['modes']['cos_phi_p']['v_pcc_pu']):.4f}",
        "week_v_qu": f"{max(wk['modes']['qu_droop']['v_pcc_pu']):.4f}",
        # Export caps
        "cap": f"{cap}", "f1_qu_capped": f"{H['f1_qu_mw'] / (cap / 100.0):.2f}",
        "gpz_capped": f"{gpz_unc / (cap / 100.0):.2f}", "gpz_unc": f"{gpz_unc:.2f}",
        "pv_year": f"{H['pv_year']}", "pv_dc_yield": f"{H['pv_dc_yield']:,.1f}", "pv_flh": f"{H['pv_flh']:,.1f}",
        "pv_peak": f"{H['pv_peak_pu']:.3f}",
        "hl_curt": f"{hl['curtailed_energy_pct']:.2f}", "hl_hours": f"{hl['curtailed_hours_per_yr']:,}",
        "hl_gain": f"{hl['energy_gain_vs_firm_pct']:.1f}",
        "hl_mw_gain": f"{100.0 * (hl['installed_per_export_mw'] - 1.0):.1f}",
        "hl_bess": f"{hl['bess_lost_energy_pct']:.2f}",
        "curt_min": f"{H['curt_hl_min_pct']:.2f}", "curt_max": f"{H['curt_hl_max_pct']:.2f}",
        "curt_med": f"{H['curt_hl_median_pct']:.2f}", "curt_50": f"{cu[50]['curtailed_energy_pct']:.2f}",
        # N-1
        "n_firm": f"{N['p_firm_mw']:.2f}", "n_existing": f"{N['p_existing_mw']:.0f}",
        "n_capped_mw": f"{N['capped_pv_mw']:.2f}", "n_cap_pct": f"{N['export_cap_share'] * 100:.0f}",
        "n_pool_pv": f"{N['pooling_pv_mw']:.2f}", "n_pool_wind": f"{N['pooling_wind_mw']:.2f}",
        "n_pool_bess_mw": f"{N['pooling_bess_mw']:.2f}", "n_pool_bess_mwh": f"{N['pooling_bess_mwh']:.2f}",
        "n_ratio": f"{N['export_gwh_pooling_bess'] / N['export_gwh_firm_pv']:.2f}",
        "n_capped_more": f"{N['export_gwh_capped_pv'] / N['export_gwh_firm_pv'] * 100 - 100:.1f}",
        "pv_wind_corr": f"{H['pv_wind_corr']:.3f}", "hours_pv_wind_80": f"{H['hours_pv_and_wind_above_80pct']:,}",
        "hours_pv_limit": f"{H['hours_pv_at_limit']:,}", "min_load": f"{H['min_load_total_mw']:.2f}",
        "min_load_at_pv_limit": f"{H['min_load_at_pv_limit_mw']:.2f}",
        "wind_flh": f"{H['wind_flh']:,.0f}",
        # Verification
        "v_r": f"{V['r_pu']}", "v_x": f"{V['x_pu']}", "v_p1": f"{V['p1_mw']:.2f}", "v_q1": f"{V['q1_mvar']:.2f}",
        "v_v0": f"{V['v0_pu']:.3f}", "v_iter": f"{V['nr_iterations']}",
        "v_v1_ex": f"{V['v1_exact_pu']:.10f}", "v_v1_nr": f"{V['v1_nr_pu']:.10f}",
        "v_v_err": f"{V['v_abs_error_pu']:.2e}",
        "v_th_ex": f"{V['theta1_exact_rad']:.10f}", "v_th_nr": f"{V['theta1_nr_rad']:.10f}",
        "v_th_err": f"{V['theta_abs_error_rad']:.2e}",
        "v_pl_ex": f"{V['p_loss_exact_mw']:.10f}", "v_pl_nr": f"{V['p_loss_nr_mw']:.10f}",
        "v_pl_err": f"{V['p_loss_error_mw']:.2e}",
        "v_pb_err": f"{V['p_balance_error_mw']:.2e}", "v_qb_err": f"{V['q_balance_error_mvar']:.2e}",
        "qu_cancel_pct": f"{0.33 / fd['F1']['rx_ratio'] * 100:.0f}",
    }
    for k in ["F1", "F2", "F3", "GPZ_N1"]:
        for rc in ["uncontrolled", "cos_phi_p", "qu_droop"]:
            v[f"hc_{k}_{rc}"] = mw(k, rc)
    # Plant sizes by location, for the NC RfG type classification
    sizes = {k: [hc[(k, rc)]["hosting_capacity_mw"] for rc in ["uncontrolled", "cos_phi_p", "qu_droop"]]
             for k in ["F1", "F2", "F3", "GPZ_N1"]}
    v["typeb_lo"] = f"{min(sizes['F1'] + sizes['F2']):.2f}"
    v["typeb_hi"] = f"{max(sizes['F1'] + sizes['F2']):.2f}"
    v["f3_lo"], v["f3_hi"] = f"{min(sizes['F3']):.2f}", f"{max(sizes['F3']):.2f}"
    v["gpz_lo"] = f"{min(sizes['GPZ_N1']):.2f}"
    for key in ["max_s_firm_pv_mva", "max_s_capped_pv_mva", "max_s_pooling_bess_mva", "export_gwh_firm_pv",
                "export_gwh_capped_pv", "export_gwh_pooling_bess", "capped_curtailed_pct", "pooling_lost_bess_pct",
                "pooling_spilled_nobess_pct"]:
        v[f"n_{key}"] = f"{N[key]:.2f}"
    for key in ["hours_above_90pct_firm_pv", "hours_above_90pct_capped_pv", "hours_above_90pct_pooling_bess",
                "hours_over_limit_firm_pv", "hours_over_limit_capped_pv", "hours_over_limit_pooling_bess"]:
        v[f"n_{key}"] = f"{N[key]:,}"
    return v


def render_readme(summary: dict) -> str:
    """README.md text for a pipeline summary; raises KeyError on a template token without a value."""
    values = readme_values(summary)
    text = TEMPLATE_FILE.read_text(encoding="utf-8")
    return re.sub(r"<<([a-zA-Z0-9_]+)>>", lambda m: values[m.group(1)], text)
