#!/usr/bin/env python3
"""
Run/fill-matched DAQ config loader, PMU fill-level anchor, and automated
inter-station timing QA gate for TI18 MuFilter digitization (Step 4).

Supports both DAQ configuration directory formats:
  1. 2024-2026 flat CSV/JSON (e.g. run_011675, run_012905):
     fe.csv, channels.csv, qdc_cal.csv, [boards.csv], [board_mapping.json]
  2. 2023 TOML + per-board subdirectories (e.g. conf_230329_, conf_muons_2023_):
     board_mapping.toml, <board_dir>/{board.toml,channels.csv,thresholds.csv,qdc_cal.csv}
"""
import csv
import glob
import json
import os
import re
from collections import defaultdict
import numpy as np

# Default LSB -> mV conversion factors from TOFPET2 hardware specs
LSB_DAC_MV = {"t1": 4.468, "t2": 13.026, "e": 13.026}

# Reference Pure-MIP group medians [QDC] from run_006640 (TI18 2023 matched baseline)
DEFAULT_TI18_REF_MEDIANS = {
    "vt_pl0": 13.60,
    "vt_pl1": 16.00,
    "us_pl0_L": 5.83,
    "us_pl0_R": 5.59,
    "us_pl1_L": 8.50,
    "us_pl1_R": 5.45,
    "us_pl2_L": 5.91,
    "us_pl2_R": 8.82,
    "us_pl3_L": 5.58,
    "us_pl3_R": 3.80,
    "us_pl4_L": 11.90,
    "us_pl4_R": 4.23,
    "dsh_pl0": 24.92,
    "dsh_pl1": 34.80,
    "dsh_pl2": 34.97,
    "dsv": 54.41,
}

# Mapping from group name to mufi_digi_params_ti18_v5.json k_/off_ and C++ MuFilter conf keys
GROUP_TO_PARAM_KEYS = {
    "vt_pl0": ("k_vt0", "off_vt0", "OpticalScaleVetoPl0"),
    "vt_pl1": ("k_vt1", "off_vt1", "OpticalScaleVetoPl1"),
    "us_pl0_L": ("k_us_pl0_L", "off_us_pl0_L", "OpticalScaleUsPl0Left"),
    "us_pl0_R": ("k_us_pl0_R", "off_us_pl0_R", "OpticalScaleUsPl0Right"),
    "us_pl1_L": ("k_us_pl1_L", "off_us_pl1_L", "OpticalScaleUsPl1Left"),
    "us_pl1_R": ("k_us_pl1_R", "off_us_pl1_R", "OpticalScaleUsPl1Right"),
    "us_pl2_L": ("k_us_pl2_L", "off_us_pl2_L", "OpticalScaleUsPl2Left"),
    "us_pl2_R": ("k_us_pl2_R", "off_us_pl2_R", "OpticalScaleUsPl2Right"),
    "us_pl3_L": ("k_us_pl3_L", "off_us_pl3_L", "OpticalScaleUsPl3Left"),
    "us_pl3_R": ("k_us_pl3_R", "off_us_pl3_R", "OpticalScaleUsPl3Right"),
    "us_pl4_L": ("k_us_pl4_L", "off_us_pl4_L", "OpticalScaleUsPl4Left"),
    "us_pl4_R": ("k_us_pl4_R", "off_us_pl4_R", "OpticalScaleUsPl4Right"),
    "dsh_pl0": ("k_dsh_pl0", "off_dsh_pl0", "OpticalScaleDsHPl0"),
    "dsh_pl1": ("k_dsh_pl1", "off_dsh_pl1", "OpticalScaleDsHPl1"),
    "dsh_pl2": ("k_dsh_pl2", "off_dsh_pl2", "OpticalScaleDsHPl2"),
    "dsv": ("k_dsv", "off_dsv", "OpticalScaleDsV"),
}

_SM_CHS = {2, 5, 10, 13}
_LG_L = {0, 1, 3, 4, 6, 7}


def _opt_float(val):
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "null"):
        return None
    return float(s)


def _opt_int(val, default=0):
    s = str(val).strip() if val is not None else ""
    if not s:
        return default
    return int(float(s))


def _parse_gq(val):
    s = str(val).strip()
    if not s:
        return None
    if "_" in s:
        s = s.replace("_", ".")
    return float(s)


def _thr_dac_to_mv(dac, lsb, kind):
    if dac is None:
        return None
    ref_lsb = {"t1": 59.0, "t2": 50.0, "e": 50.0}[kind]
    scale = (float(lsb) / ref_lsb) if lsb else 1.0
    return float(dac) * LSB_DAC_MV[kind] * scale


def _parse_delay_ns(val):
    s = str(val).strip().lower().replace("_ns", "").replace("ns", "")
    if not s or s in ("off", "none", "false"):
        return 0.0
    return float(s)


def _parse_simple_toml(path):
    """Minimal dependency-free parser for board.toml / board_mapping.toml."""
    data = {}
    cur = data
    with open(path) as f:
        for raw in f:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[[") and line.endswith("]]"):
                key = line[2:-2].strip()
                arr = data.setdefault(key, [])
                cur = {}
                arr.append(cur)
            elif line.startswith("[") and line.endswith("]"):
                sec = line[1:-1].strip()
                parts = sec.split(".")
                cur = data
                for p in parts:
                    cur = cur.setdefault(p, {})
            elif "=" in line:
                k, v = line.split("=", 1)
                k = k.strip()
                v = v.strip()
                if (v.startswith("'") and v.endswith("'")) or (v.startswith('"') and v.endswith('"')):
                    val = v[1:-1]
                elif v.startswith("[") and v.endswith("]"):
                    inner = v[1:-1].strip()
                    if not inner:
                        val = []
                    else:
                        items = [x.strip() for x in inner.split(",")]
                        parsed = []
                        for x in items:
                            if (x.startswith("'") and x.endswith("'")) or (x.startswith('"') and x.endswith('"')):
                                parsed.append(x[1:-1])
                            else:
                                parsed.append(int(x) if re.fullmatch(r"-?\d+", x) else float(x))
                        val = parsed
                elif v.lower() in ("true", "false"):
                    val = v.lower() == "true"
                elif re.fullmatch(r"-?\d+", v):
                    val = int(v)
                else:
                    try:
                        val = float(v)
                    except ValueError:
                        val = v
                cur[k] = val
    return data


def _subsystem_from_board_mapping(cfg_dir, layout):
    """Return map board_id -> 'veto' | 'us' | 'ds'."""
    board_sub = {}
    if layout == "flat_csv":
        bm_path = os.path.join(cfg_dir, "board_mapping.json")
        if os.path.exists(bm_path):
            bm = json.load(open(bm_path))
            for sub_key, norm in [("veto", "veto"), ("us", "us"), ("ds", "ds")]:
                for _, entry in bm.get(sub_key, {}).items():
                    if isinstance(entry, dict) and "board" in entry:
                        board_sub[int(entry["board"])] = norm
            return board_sub
        # Fallback to configuration.json board names (muon_1..3=US, 4..6=DS, veto*=veto)
        cj_path = os.path.join(cfg_dir, "configuration.json")
        if os.path.exists(cj_path):
            cj = json.load(open(cj_path))
            for b in cj.get("boards", []):
                bid = int(b["id"])
                name = str(b.get("name", "")).lower()
                if "veto" in name:
                    board_sub[bid] = "veto"
                elif name in ("muon_1", "muon_2", "muon_3"):
                    board_sub[bid] = "us"
                elif name in ("muon_4", "muon_5", "muon_6"):
                    board_sub[bid] = "ds"
    else:
        bm_toml = os.path.join(cfg_dir, "board_mapping.toml")
        if os.path.exists(bm_toml):
            bm = _parse_simple_toml(bm_toml)
            for sub_key, norm in [("veto", "veto"), ("us", "us"), ("ds", "ds")]:
                for _, entry in bm.get(sub_key, {}).items():
                    if isinstance(entry, dict) and "board" in entry:
                        board_sub[int(entry["board"])] = norm
    return board_sub


def _summarize_subsystems(rows):
    """Aggregate per-subsystem median TOFPET thresholds, gains, and calibration."""
    out = {}
    for sub in ("veto", "us", "ds"):
        srows = [r for r in rows if r["sub"] == sub]
        if not srows:
            continue
        def med(key):
            vals = [r[key] for r in srows if r.get(key) is not None and np.isfinite(r[key])]
            return round(float(np.median(vals)), 4) if vals else None
        out[sub] = {
            "n_channels": len(srows),
            "n_masked": int(sum(1 for r in srows if r.get("masked", 0) != 0)),
            "g_q": med("g_q"),
            "lsb_thr_t1": med("lsb_thr_t1"),
            "lsb_thr_t2": med("lsb_thr_t2"),
            "lsb_thr_e": med("lsb_thr_e"),
            "thr_t1_dac": med("thr_t1"),
            "thr_t2_dac": med("thr_t2"),
            "thr_e_dac": med("thr_e"),
            "thr_t1_mV": med("thr_t1_mV"),
            "thr_t2_mV": med("thr_t2_mV"),
            "thr_e_mV": med("thr_e_mV"),
            "d_mean": med("d_mean"),
            "do_t1_delay_ns": med("do_t1_delay_ns"),
        }
    return out


def load_daq_config(config_dir):
    """
    Parse either 2024-2026 flat CSV/JSON or 2023 conf_* TOML+CSV DAQ config directory.
    Returns metadata, per-subsystem summary, and MuFilter/TOFPET conf parameter suggestions.
    """
    if not os.path.isdir(config_dir):
        raise FileNotFoundError(f"DAQ config directory not found: {config_dir}")

    is_flat = os.path.exists(os.path.join(config_dir, "fe.csv")) and os.path.exists(os.path.join(config_dir, "channels.csv"))
    is_toml = os.path.exists(os.path.join(config_dir, "board_mapping.toml"))
    if not is_flat and not is_toml:
        raise ValueError(f"Unrecognized DAQ config layout in {config_dir}")

    layout = "flat_csv" if is_flat else "toml_subdir"
    board_sub = _subsystem_from_board_mapping(config_dir, layout)
    rows = []

    if layout == "flat_csv":
        fe_lsb = {}
        with open(os.path.join(config_dir, "fe.csv")) as f:
            for r in csv.DictReader(f):
                fe_lsb[(int(r["board_id"]), int(r["fe_id"]))] = (
                    float(r["lsb_thr_t1"]), float(r["lsb_thr_t2"]), float(r["lsb_thr_e"])
                )
        qdc_d = defaultdict(list)
        qdc_path = os.path.join(config_dir, "qdc_cal.csv")
        if os.path.exists(qdc_path):
            with open(qdc_path) as f:
                for r in csv.DictReader(f):
                    qdc_d[(int(r["board_id"]), int(r["fe_id"]), int(r["channel"]))].append(float(r["d"]))
        with open(os.path.join(config_dir, "channels.csv")) as f:
            for r in csv.DictReader(f):
                bid = int(r["board_id"])
                sub = board_sub.get(bid)
                if sub not in ("veto", "us", "ds"):
                    continue
                fe = int(r["fe_id"]); ch = int(r["channel"])
                lt1, lt2, le = fe_lsb.get((bid, fe), (59.0, 50.0, 50.0))
                t1 = _opt_float(r.get("thr_t1")); t2 = _opt_float(r.get("thr_t2")); te = _opt_float(r.get("thr_e"))
                gq = _parse_gq(r.get("g_q", ""))
                if gq is None and t1 is None and t2 is None:
                    continue
                ds = qdc_d.get((bid, fe, ch))
                rows.append({
                    "sub": sub, "board": bid, "fe": fe, "ch": ch,
                    "masked": _opt_int(r.get("masked", 0), 0),
                    "g_q": gq,
                    "lsb_thr_t1": lt1, "lsb_thr_t2": lt2, "lsb_thr_e": le,
                    "thr_t1": t1, "thr_t2": t2, "thr_e": te,
                    "thr_t1_mV": _thr_dac_to_mv(t1, lt1, "t1"),
                    "thr_t2_mV": _thr_dac_to_mv(t2, lt2, "t2"),
                    "thr_e_mV": _thr_dac_to_mv(te, le, "e"),
                    "d_mean": float(np.mean(ds)) if ds else None,
                    "do_t1_delay_ns": _parse_delay_ns(r.get("do_t1_delay", 0)),
                })
    else:
        # 2023 conf_* TOML + per-board subdir layout
        dir_sub = {}
        cj_path = os.path.join(config_dir, "configuration.json")
        if os.path.exists(cj_path):
            cj = json.load(open(cj_path))
            for b in cj.get("boards", []):
                bid = int(b["id"]); cp = str(b.get("conf_path", b.get("name", "")))
                if bid in board_sub and cp:
                    dir_sub[cp] = board_sub[bid]
        # Default canonical MuFilter subdir mapping when configuration.json absent
        for dname in sorted(os.listdir(config_dir)):
            full = os.path.join(config_dir, dname)
            if not os.path.isdir(full):
                continue
            sub = dir_sub.get(dname)
            if sub is None:
                if dname.startswith("veto"): sub = "veto"
                elif dname in ("muon_1", "muon_2", "muon_3", "muon_us1", "muon_us2", "muon_us3"): sub = "us"
                elif dname in ("muon_4", "muon_5", "muon_6", "muon_ds1", "muon_ds2", "muon_ds3"): sub = "ds"
            if sub not in ("veto", "us", "ds"):
                continue
            fe_lsb = {}
            btoml = os.path.join(full, "board.toml")
            if os.path.exists(btoml):
                bt = _parse_simple_toml(btoml)
                for fe_e in bt.get("fe", []):
                    fe_lsb[int(fe_e["fe_id"])] = (
                        float(fe_e.get("lsb_thr_t1", 59.0)),
                        float(fe_e.get("lsb_thr_t2", 50.0)),
                        float(fe_e.get("lsb_thr_e", 50.0)),
                    )
            thr_map = {}
            th_path = os.path.join(full, "thresholds.csv")
            if os.path.exists(th_path):
                with open(th_path) as f:
                    for r in csv.DictReader(f):
                        thr_map[(int(r["tofpet_id"]), int(r["channel"]))] = (
                            float(r["thr_t1"]), float(r["thr_t2"]), float(r["thr_e"])
                        )
            qdc_d = defaultdict(list)
            qp = os.path.join(full, "qdc_cal.csv")
            if os.path.exists(qp):
                with open(qp) as f:
                    for r in csv.DictReader(f):
                        qdc_d[(int(r["tofpet_id"]), int(r["channel"]))].append(float(r["d"]))
            ch_path = os.path.join(full, "channels.csv")
            if os.path.exists(ch_path):
                with open(ch_path) as f:
                    for r in csv.DictReader(f):
                        fe = int(r["tofpet_id"]); ch = int(r["channel"])
                        lt1, lt2, le = fe_lsb.get(fe, (59.0, 50.0, 50.0))
                        t1, t2, te = thr_map.get((fe, ch), (30.0, 15.0, 10.0))
                        ds = qdc_d.get((fe, ch))
                        rows.append({
                            "sub": sub, "board": dname, "fe": fe, "ch": ch,
                            "masked": _opt_int(r.get("masked", 0), 0),
                            "g_q": _parse_gq(r.get("g_q", "")),
                            "lsb_thr_t1": lt1, "lsb_thr_t2": lt2, "lsb_thr_e": le,
                            "thr_t1": t1, "thr_t2": t2, "thr_e": te,
                            "thr_t1_mV": _thr_dac_to_mv(t1, lt1, "t1"),
                            "thr_t2_mV": _thr_dac_to_mv(t2, lt2, "t2"),
                            "thr_e_mV": _thr_dac_to_mv(te, le, "e"),
                            "d_mean": float(np.mean(ds)) if ds else None,
                            "do_t1_delay_ns": _parse_delay_ns(r.get("do_t1_delay", 0)),
                        })

    sub_summary = _summarize_subsystems(rows)
    conf_overrides = {}
    if "veto" in sub_summary and sub_summary["veto"]["g_q"] is not None:
        conf_overrides["TOFPETVetoGainQ"] = sub_summary["veto"]["g_q"]
    if "us" in sub_summary and sub_summary["us"]["g_q"] is not None:
        conf_overrides["TOFPETUsGainQ"] = sub_summary["us"]["g_q"]
    if "ds" in sub_summary and sub_summary["ds"]["g_q"] is not None:
        conf_overrides["TOFPETDsGainQ"] = sub_summary["ds"]["g_q"]
    # Threshold hardware note: DS uses uniform representative TOFPET threshold params when consistent
    if "ds" in sub_summary and sub_summary["ds"]["thr_t2_mV"] is not None:
        conf_overrides["TOFPETThrT1mV"] = sub_summary["ds"]["thr_t1_mV"]
        conf_overrides["TOFPETThrT2mV"] = sub_summary["ds"]["thr_t2_mV"]
        conf_overrides["TOFPETThrEmV"] = sub_summary["ds"]["thr_e_mV"]

    return {
        "config_dir": config_dir,
        "layout": layout,
        "n_rows": len(rows),
        "subsystems": sub_summary,
        "conf_overrides": conf_overrides,
    }


def _group_from_det_ch(det, ch):
    s = det // 10000
    pl = (det // 1000) % 10
    bar = det % 1000
    if s == 1:
        return f"vt_pl{0 if pl == 0 else 1}"
    if s == 2:
        if ch in _SM_CHS:
            return "us_sm"
        return f"us_pl{pl}_{'L' if ch in _LG_L else 'R'}"
    if s == 3:
        return "dsv" if bar > 59 else f"dsh_pl{pl}"
    return "other"


def anchor_fill_from_pmu(source, params_json=None, ref_medians=None, min_hits=50, out_json=None):
    """
    Derive fill-level optical scale multipliers alpha_grp = (med_fill - off_grp) / (med_ref - off_grp)
    from a fill's PMU / Pure-MIP control stream (ROOT sel file/glob with cat==2, or dict of arrays).
    Keeps TOFPET and saturation parameters frozen; outputs C++ OpticalScale* multipliers.
    """
    if params_json is None:
        params_json = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mufi_digi_params_ti18_v5.json")
    with open(params_json) as f:
        base_p = json.load(f)["tuned_params"]
    if ref_medians is None:
        ref_medians = DEFAULT_TI18_REF_MEDIANS

    grp_vals = defaultdict(list)
    if isinstance(source, dict):
        for di, ci, qi in zip(source["det"], source["ch"], source["qdc"]):
            g = _group_from_det_ch(int(di), int(ci))
            if g in ref_medians:
                grp_vals[g].append(float(qi))
    else:
        import ROOT
        ROOT.gROOT.SetBatch(True)
        paths = sorted(glob.glob(source)) if ("*" in source or "?" in source) else [source]
        ch_t = ROOT.TChain("sel")
        for p in paths:
            ch_t.Add(p)
        for ev in ch_t:
            if int(ev.cat) != 2:
                continue
            for di, ci, qi in zip(ev.sig_det, ev.sig_ch, ev.sig_qdc):
                g = _group_from_det_ch(int(di), int(ci))
                if g in ref_medians:
                    grp_vals[g].append(float(qi))

    alphas = {}
    fill_medians = {}
    conf_multipliers = {}
    us_alphas = []
    for g, m_ref in ref_medians.items():
        k_key, off_key, cxx_key = GROUP_TO_PARAM_KEYS[g]
        off = float(base_p.get(off_key, 0.0))
        vals = grp_vals.get(g, [])
        if len(vals) >= min_hits:
            m_fill = float(np.median(vals))
            num = max(m_fill - off, 0.3)
            den = max(float(m_ref) - off, 0.3)
            alpha = float(np.clip(num / den, 0.50, 2.00))
        else:
            m_fill = float(m_ref)
            alpha = 1.0
        fill_medians[g] = round(m_fill, 4)
        alphas[g] = round(alpha, 5)
        conf_multipliers[cxx_key] = alpha
        if g.startswith("us_pl"):
            us_alphas.append(alpha)

    if us_alphas:
        us_mean_alpha = float(np.mean(us_alphas))
        alphas["us_sm"] = round(us_mean_alpha, 5)
        conf_multipliers["OpticalScaleUsSmall"] = us_mean_alpha

    # Approximate global dV_over equivalent using observed ~0.63/V QDC sensitivity
    all_log = [np.log(alphas[g]) for g in ref_medians if alphas[g] > 0]
    dv_est = float(np.mean(all_log) / 0.63) if all_log else 0.0

    payload = {
        "source": str(source) if not isinstance(source, dict) else "arrays",
        "min_hits": int(min_hits),
        "dv_over_equiv_V": round(dv_est, 4),
        "fill_medians": fill_medians,
        "ref_medians": {k: float(v) for k, v in ref_medians.items()},
        "alphas": alphas,
        "conf_multipliers": conf_multipliers,
    }
    if out_json is not None:
        with open(out_json, "w") as f:
            json.dump(payload, f, indent=2)
    return payload


def check_interstation_timing_qa(path_or_glob, max_events=15000, max_files=4,
                                 min_sel_events_per_file=50,
                                 dt_min=0.25, dt_max=0.95, p95_max=1.25,
                                 split4_frac_max=0.015):
    """
    Automated inter-station Delta-t QA gate supporting both raw/converted ROOT
    trees (rawConv / cbmsim) and pre-selected MuonDIS trees (sel).
    Flags/rejects clock-shifted runs such as run_005957 (4-clock Veto offset).
    """
    import ROOT
    ROOT.gROOT.SetBatch(True)
    paths = sorted(glob.glob(path_or_glob)) if ("*" in path_or_glob or "?" in path_or_glob) else [path_or_glob]
    paths = paths[:max_files]
    if not paths:
        return {"status": "ERROR", "reasons": ["no_files_found"], "paths": []}

    f0 = ROOT.TFile.Open(paths[0])
    if not f0 or f0.IsZombie():
        return {"status": "ERROR", "reasons": ["cannot_open_file"], "paths": paths}
    has_sel = bool(f0.Get("sel"))
    tree_name = "sel" if has_sel else ("rawConv" if f0.Get("rawConv") else "cbmsim")
    f0.Close()

    signed_dt = []
    abs_dt = []
    n_events_read = 0
    vt_only = 0
    split_dt4 = 0

    if tree_name == "sel":
        ch_t = ROOT.TChain("sel")
        for p in paths:
            ch_t.Add(p)
        n_tot = int(ch_t.GetEntries())
        n_lim = min(n_tot, max_events) if max_events > 0 else n_tot
        for i in range(n_lim):
            ch_t.GetEntry(i)
            n_events_read += 1
            dets = np.asarray(ch_t.sig_det, dtype=np.int32)
            ts = np.asarray(ch_t.sig_time, dtype=np.float64)
            vt = ts[dets // 10000 == 1]
            us = ts[dets // 10000 == 2]
            if len(vt) > 0 and len(us) > 0:
                d = float(np.median(us) - np.median(vt))
                signed_dt.append(d)
                abs_dt.append(abs(d))
    else:
        ch_t = ROOT.TChain(tree_name)
        for p in paths:
            ch_t.Add(p)
        ch_t.SetBranchStatus("*", 0)
        ch_t.SetBranchStatus("EventHeader*", 1)
        ch_t.SetBranchStatus("Digi_MuFilterHits*", 1)
        n_tot = int(ch_t.GetEntries())
        n_lim = min(n_tot, max_events) if max_events > 0 else n_tot
        prev_vt_t = None
        for i in range(n_lim):
            ch_t.GetEntry(i)
            n_events_read += 1
            et = int(ch_t.EventHeader.GetEventTime())
            vt_t, us_t, ds_t = [], [], []
            for h in ch_t.Digi_MuFilterHits:
                if not h.isValid():
                    continue
                s = h.GetDetectorID() // 10000
                for kv in h.GetAllTimes():
                    tv = float(kv.second)
                    if s == 1:
                        vt_t.append(tv)
                    elif s == 2:
                        us_t.append(tv)
                    elif s == 3:
                        ds_t.append(tv)
            hv, hu, hd = len(vt_t) > 0, len(us_t) > 0, len(ds_t) > 0
            if hv and hu:
                d = float(np.median(us_t) - np.median(vt_t))
                signed_dt.append(d)
                abs_dt.append(abs(d))
            if prev_vt_t is not None and (not hv) and (hu or hd):
                if 3 <= (et - prev_vt_t) <= 5:
                    split_dt4 += 1
            if hv and not hu and not hd:
                vt_only += 1
                prev_vt_t = et
            else:
                prev_vt_t = None

    s_arr = np.asarray(signed_dt, dtype=np.float64)
    a_arr = np.asarray(abs_dt, dtype=np.float64)
    med_dt = float(np.median(s_arr)) if len(s_arr) else float("nan")
    p95_abs = float(np.quantile(a_arr, 0.95)) if len(a_arr) else float("nan")
    split4_frac = float(split_dt4 / max(1, vt_only)) if tree_name != "sel" else None

    reasons = []
    if len(s_arr) < 10:
        reasons.append(f"low_coin_stats({len(s_arr)})")
    if np.isfinite(med_dt) and not (dt_min <= med_dt <= dt_max):
        reasons.append(f"dt_us_vt_out_of_window({med_dt:+.3f} clks)")
    if np.isfinite(p95_abs) and p95_abs > p95_max:
        reasons.append(f"p95_abs_dt_high({p95_abs:.3f} clks)")
    if tree_name == "sel" and (n_tot / max(1, len(paths))) < min_sel_events_per_file:
        reasons.append(f"low_matched_yield({n_tot / max(1, len(paths)):.1f}/file)")
    if split4_frac is not None and vt_only >= 50 and split4_frac > split4_frac_max:
        reasons.append(f"split_veto_lead_dt4({split_dt4}/{vt_only}={split4_frac:.3f})")

    est_shift = None
    if reasons and np.isfinite(med_dt):
        # Nominal healthy t_US - t_VT is ~0.60 clks
        est_shift = round(med_dt - 0.60, 2)

    return {
        "status": "PASS" if not reasons else "REJECT_CLOCK_OFFSET",
        "tree": tree_name,
        "n_files": len(paths),
        "n_events_total": n_tot if tree_name == "sel" else n_events_read,
        "n_coin": int(len(s_arr)),
        "med_dt_us_vt_clks": round(med_dt, 4) if np.isfinite(med_dt) else None,
        "p95_abs_dt_clks": round(p95_abs, 4) if np.isfinite(p95_abs) else None,
        "vt_only_raw": vt_only if tree_name != "sel" else None,
        "split_dt4_raw": split_dt4 if tree_name != "sel" else None,
        "split4_frac": round(split4_frac, 4) if split4_frac is not None else None,
        "estimated_offset_clks": est_shift,
        "reasons": reasons,
    }
