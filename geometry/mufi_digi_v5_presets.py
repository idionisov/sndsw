"""Shared loader for validated v5 MuFilter digitization presets (TB23 and TI18)."""

import json
import os
import sys
import shipunit as u

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))

_NOMINAL_QDC_SPAN = {
    "tb23": {
        "TOFPETQDCNomRangeVt": 231.19,
        "TOFPETQDCNomRangeUs": 231.19,
        "TOFPETQDCNomRangeUs01": 231.19,
        "TOFPETQDCNomRangeUs2": 237.24,
        "TOFPETQDCNomRangeUs3": 220.31,
        "TOFPETQDCNomRangeUs4": 235.62,
        "TOFPETQDCNomRangeDsH": 231.82,
        "TOFPETQDCNomRangeDsV": 203.08,
    },
    "ti18": {
        "TOFPETQDCNomRangeVt": 298.05,
        "TOFPETQDCNomRangeUs": 261.36,
        "TOFPETQDCNomRangeUs01": 261.36,
        "TOFPETQDCNomRangeUs2": 272.33,
        "TOFPETQDCNomRangeUs3": 246.33,
        "TOFPETQDCNomRangeUs4": 258.22,
        "TOFPETQDCNomRangeDsH": 253.73,
        "TOFPETQDCNomRangeDsV": 263.34,
    },
}


def load_v5_preset(profile):
    """Load tuned v5 parameter JSON for 'tb23' or 'ti18'."""
    path = os.path.join(_THIS_DIR, f"mufi_digi_params_{profile}_v5.json")
    with open(path, "r") as f:
        return json.load(f)


def _build_v5_conf_dict(profile):
    """Build typed MuFilter conf_par dictionary for 'tb23' or 'ti18'."""
    payload = load_v5_preset(profile)
    p = payload["tuned_params"]
    pars = {
        # Fixed hardware / waveform TOFPET2 parameters
        "TOFPETClockMHz": 160.0,
        "TOFPETGainT": 3000.0,
        "TOFPETGainE": 300.0,
        "TOFPETVetoGainQ": 2.50,
        "TOFPETUsGainQ": 2.50,
        "TOFPETDsGainQ": 2.50,
        "TOFPETUs4GainQ": 3.65 if profile == "tb23" else 2.50,
        "TOFPETQDCIntgCycles": 25,
        "TOFPETDeadTimeNs": 100.0 * u.ns,
        "TOFPETEventWindowNs": 100.0 * u.ns,
        "TOFPETTauRecNs": float(p["tauRecNs"]) * u.ns,
        "TOFPETTauInNs": float(p.get("tauInNs", 52.0)) * u.ns,
        "TOFPETLsbThrT1mV": 4.468,
        "TOFPETLsbThrT2mV": 13.026,
        "TOFPETLsbThrEmV": 13.026,
        "TOFPETVSatMv": 400.0,
        "TOFPETQdcBaseLsbPC": 9.0,
        "TOFPETMaskSatLimit": 0.95,
        "TOFPETAllowNegativeQDC": 1,
        "SiPMVOverSpread": 0.18,
        "UseParticleQuenching": 1,
    }

    if profile == "tb23":
        pars.update({
            "TOFPETThrT1mV": 143.0,
            "TOFPETThrT2mV": 195.4,
            "TOFPETThrEmV": 195.4,
            "SkipShortUs": 1,
            "SiPMVOverSmall": float(p["v_over"]),
        })
        for pl in range(5):
            pars[f"Upstream{pl}HasGelLeft"] = 0
            pars[f"Upstream{pl}HasGelRight"] = 0
    else:
        pars.update({
            "TOFPETGainT": float(p.get("gainT", 3000.0)),
            "TOFPETEventWindowNs": float(p.get("eventWindowNs", 100.0)) * u.ns,
            "TOFPETVetoRequireT2": int(p.get("vetoRequireT2", 0)),
            "TOFPETVetoT1DelayNs": float(p.get("vetoT1DelayNs", 0.0)) * u.ns,
            "TOFPETThrT1mV": 134.04,
            "TOFPETThrT2mV": 195.39,
            "TOFPETThrT1UsMv": 134.04,
            "TOFPETThrT2UsMv": 130.26,
            "TOFPETThrEUsMv": 130.26,
            "TOFPETThrT1UsSmallMv": 89.36,
            "TOFPETThrT2UsSmallMv": 65.13,
            "TOFPETThrEUsSmallMv": 65.13,
            "TOFPETThrEmV": 130.26,
            "TOFPETQDCIntgCyclesVt": 26,
            "TOFPETQDCIntgCyclesUs": 25,
            "TOFPETQDCIntgCyclesDsH": 25,
            "TOFPETQDCIntgCyclesDsV": 24,
            "TOFPETQdcDVt": 343.39,
            "TOFPETQdcDUs01": 298.52,
            "TOFPETQdcDUs2": 310.08,
            "TOFPETQdcDUs3": 287.11,
            "TOFPETQdcDUs4": 293.95,
            "TOFPETQdcDDsH": 290.12,
            "TOFPETQdcDDsV": 300.28,
            "SkipShortUs": 0,
            "SiPMVOverSmall": float(p["v_over_small"]),
        })

    # Tuned SiPM, electronic noise, saturation & common-mode droop
    pars.update({
        "SiPMVOver": float(p["v_over"]),
        "SiPMGainScale": 1.0,
        "TOFPETVNoiseTmV": float(p["vNoiseT_mV"]),
        "TOFPETQdcRmsLSB": float(p["qdcRMS_LSB"]),
        "TOFPETCmLoadAlphaUs": float(p["cmLoadAlpha_us"]),
        "TOFPETCmLoadAlphaDs": float(p["cmLoadAlpha_ds"]),
        "TOFPETQDCMaxScaleUs": float(p["qdcMaxScale_us"]),
        "TOFPETQDCMaxScaleUs01": float(p["qdcMaxScale_us01"]),
        "TOFPETQDCMaxScaleUs2": float(p["qdcMaxScale_us2"]),
        "TOFPETQDCMaxScaleUs3": float(p["qdcMaxScale_us3"]),
        "TOFPETQDCMaxScaleUs4": float(p["qdcMaxScale_us4"]),
        "TOFPETQDCMaxScaleDsH": float(p["qdcMaxScale_dsh"]),
        "TOFPETQDCMaxScaleDsV": float(p["qdcMaxScale_dsv"]),
        "TOFPETQDCMaxScaleVt": float(p.get("qdcMaxScale_vt", p["qdcMaxScale_us01"])),
    })
    pars.update(_NOMINAL_QDC_SPAN[profile])

    # Half-plane / subsystem optical couplings & QDC pedestal/static-cal offsets
    for pl in range(5):
        for side_json, side_cfg in (("L", "Left"), ("R", "Right")):
            pars[f"OpticalScaleUsPl{pl}{side_cfg}"] = float(p[f"k_us_pl{pl}_{side_json}"])
            pars[f"QdcOffsetUsPl{pl}{side_cfg}"] = float(p[f"off_us_pl{pl}_{side_json}"])

    if "k_us_sm" in p:
        pars["OpticalScaleUsSmall"] = float(p["k_us_sm"])
        pars["QdcOffsetUsSmall"] = float(p["off_us_sm"])

    if "k_vt0" in p:
        for pl in (0, 1):
            pars[f"OpticalScaleVetoPl{pl}"] = float(p[f"k_vt{pl}"])
            pars[f"QdcOffsetVt{pl}"] = float(p[f"off_vt{pl}"])
        pars["OpticalScaleVeto"] = float(0.5 * (p["k_vt0"] + p["k_vt1"]))

    if "k_dsh_pl0" in p:
        for pl in range(3):
            pars[f"OpticalScaleDsHPl{pl}"] = float(p[f"k_dsh_pl{pl}"])
            pars[f"QdcOffsetDsHPl{pl}"] = float(p[f"off_dsh_pl{pl}"])
        pars["OpticalScaleDsH"] = float(p["k_dsh_pl1"])
        pars["QdcOffsetDsH"] = float(p["off_dsh_pl1"])
    else:
        pars["OpticalScaleDsH"] = float(p["k_dsh"])
        pars["QdcOffsetDsH"] = float(p["off_dsh"])

    pars["OpticalScaleDsV"] = float(p["k_dsv"])
    pars["QdcOffsetDsV"] = float(p["off_dsv"])
    if "ds_v_att_len_cm" in p and p["ds_v_att_len_cm"] is not None:
        pars["DsVAttenuationLength"] = float(p["ds_v_att_len_cm"]) * u.cm
    if "ds_v_far_mirror_refl" in p and p["ds_v_far_mirror_refl"] is not None:
        pars["DownstreamVFarMirrorReflectivity"] = float(p["ds_v_far_mirror_refl"])

    dead = payload.get("dead_non_sm_channels", [])
    pars["MaskedChannels"] = ",".join(f"{int(d)}:{int(ch)}" for d, ch in dead)

    use_perch = os.environ.get("SNDSW_MUFI_PERCH", "1").strip() != "0"
    perch_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"mufi_digi_perch_{profile}_v5.json")
    if use_perch and os.path.exists(perch_path):
        with open(perch_path) as pf:
            rch = json.load(pf).get("r_ch", {})
        pars["OpticalScaleChMap"] = ",".join(f"{k}={float(v):.5f}" for k, v in sorted(rch.items()))
        # Zero parametric spread when explicit per-channel PMU scales are active to avoid double-counting dispersion
        pars["SiPMVOverSpread"] = 0.0
    else:
        pars["OpticalScaleChMap"] = ""

    daq_dir = os.environ.get("SNDSW_MUFI_DAQ_CONFIG", "").strip()
    fill_anchor = os.environ.get("SNDSW_MUFI_FILL_ANCHOR", "").strip()
    if daq_dir or fill_anchor:
        _gdir = os.path.dirname(os.path.abspath(__file__))
        if _gdir not in sys.path:
            sys.path.insert(0, _gdir)
        from mufi_daq_loader import anchor_fill_from_pmu, load_daq_config
        if daq_dir:
            daq_res = load_daq_config(daq_dir)
            for dk, dv in daq_res.get("conf_overrides", {}).items():
                pars[dk] = float(dv)
        if fill_anchor:
            if fill_anchor.endswith(".json") and os.path.exists(fill_anchor):
                with open(fill_anchor) as af:
                    mults = json.load(af).get("conf_multipliers", {})
            else:
                mults = anchor_fill_from_pmu(fill_anchor).get("conf_multipliers", {})
            for mk, mv in mults.items():
                if mk in pars:
                    pars[mk] = float(pars[mk]) * float(mv)
    return pars


def apply_mufi_digi_v5(c, default_profile="ti18"):
    """Apply tuned MuFilter and SciFi v5 parameters to a ConfigRegistry geometry config.

    Respects optional env override SNDSW_MUFI_DIGI_PROFILE in {'tb23', 'ti18', 'orig'}.
    """
    profile = os.environ.get("SNDSW_MUFI_DIGI_PROFILE", default_profile).strip().lower()
    if profile == "orig":
        return "orig"
    if profile not in ("tb23", "ti18"):
        raise ValueError(f"Unsupported SNDSW_MUFI_DIGI_PROFILE={profile!r}; use 'tb23', 'ti18', or 'orig'")

    mf = c.MuFilter
    for key, val in _build_v5_conf_dict(profile).items():
        setattr(mf, key, val)
    if hasattr(c, "Scifi"):
        apply_scifi_digi_v5(c, default_profile=profile)
    return profile


def apply_mufi_digi_v5_to_det(mufi_det, default_profile="ti18"):
    """Apply tuned MuFilter v5 parameters directly to a C++ MuFilter detector instance."""
    import ROOT
    profile = os.environ.get("SNDSW_MUFI_DIGI_PROFILE", default_profile).strip().lower()
    if profile == "orig":
        return "orig"
    if profile not in ("tb23", "ti18"):
        raise ValueError(f"Unsupported SNDSW_MUFI_DIGI_PROFILE={profile!r}; use 'tb23', 'ti18', or 'orig'")

    for key, val in _build_v5_conf_dict(profile).items():
        par_name = ROOT.TString(f"MuFilter/{key}")
        if isinstance(val, str):
            mufi_det.SetConfPar(par_name, ROOT.TString(val))
        elif isinstance(val, bool) or isinstance(val, int):
            mufi_det.SetConfPar(par_name, int(val))
        else:
            mufi_det.SetConfPar(par_name, float(val))
    return profile


def load_scifi_v5_preset(profile):
    """Load tuned SciFi v5 parameter JSON for 'tb23' or 'ti18'."""
    path = os.path.join(_THIS_DIR, f"scifi_digi_params_{profile}_v5.json")
    with open(path, "r") as f:
        return json.load(f)


def _build_scifi_v5_conf_dict(profile):
    """Build typed SciFi conf_par dictionary for 'tb23' or 'ti18'.

    All numeric parameters are stored as float so Scifi::GetConfParOr(...) retrieves
    them uniformly from conf_floats; MaskedChannels is stored as a comma-separated string.
    """
    payload = load_scifi_v5_preset(profile)
    p = payload["tuned_params"]
    hw = payload["hw_scalars"]
    pars = {
        "UseWaveformV5": 1.0,
        "OpticalScale": float(p["k_opt"]),
        "SiPMNCells": float(p["nCells"]),
        "SiPMVOver": float(p["v_over"]),
        "SiPMGainScale": float(p["gainScale"]),
        "SiPMPdeScale": float(p["pdeScale"]),
        "SiPMPCtScale": float(p["pCtScale"]),
        "SiPMPAp": float(p["pAp"]),
        "SiPMTauRecNs": float(p["tauRecSipmNs"]) * u.ns,
        "SiPMPXtalkAdj": float(p["p_xtalk_adj"]),
        "SiPMVOverDroopAlpha": float(p["vOverDroopAlpha"]),
        "TOFPETClockMHz": float(hw["clockFreqMHz"]),
        "TOFPETGainT": float(hw["g_t"]),
        "TOFPETGainE": float(hw["g_e"]),
        "TOFPETGainQ": float(hw["g_q"]),
        "TOFPETRequireT2": float(hw["requireT2"]),
        "TOFPETThrT1mV": float(hw["thrT1_mV"]),
        "TOFPETThrT2mV": float(hw["thrT2_mV"]),
        "TOFPETThrEmV": float(hw["thrE_mV"]),
        "TOFPETQDCIntgCycles": float(hw["qdcIntgCycles"]),
        "TOFPETT1DelayNs": float(hw["t1DelayNs"]) * u.ns,
        "TOFPETEventWindowNs": float(hw["eventWindowNs"]) * u.ns,
        "TOFPETQDCNomRangeLSB": float(hw["qdcNomRange_LSB"]),
        "TOFPETQDCMaxScale": float(p["qdcMaxScale"]),
        "TOFPETQDCMaxRangeLSB": 400.0,
        "TOFPETQdcOffset": float(p["qdcOffset"]),
        "TOFPETCmLoadAlpha": float(p["cmLoadAlpha"]),
        "TOFPETCmPedAlpha": float(p["cmPedAlpha"]),
        "TOFPETCmNoiseAlpha": float(p["cmNoiseAlpha"]),
        "TOFPETTauInNs": float(p["tauInNs"]) * u.ns,
        "TOFPETTauRecNs": float(p["tauRecTofpetNs"]) * u.ns,
        "TOFPETTauScintRiseNs": float(p["tauScintRiseNs"]) * u.ns,
        "TOFPETTauScintDecayNs": float(p["tauScintDecayNs"]) * u.ns,
        "TOFPETVSatMv": float(p["vSat_mV"]),
        "TOFPETVNoiseTmV": float(p["vNoiseT_mV"]),
        "TOFPETQdcRmsLSB": float(p["qdcRMS_LSB"]),
        "TOFPETQdcBaseLsbPC": float(p["qdcBaseLSB_pC"]),
        "TOFPETDeadTimeNs": float(p["deadTimeNs"]) * u.ns,
        "TOFPETMaskSatLimit": float(p["maskSatLimit"]),
        "TOFPETAllowNegativeQDC": float(p["allowNegativeQDC"]),
        "MaskedChannels": ",".join(str(int(d)) for d in payload.get("masked_channels", [])),
    }
    return pars


def apply_scifi_digi_v5(c, default_profile="ti18"):
    """Apply tuned SciFi v5 parameters to a ConfigRegistry geometry config."""
    profile = os.environ.get("SNDSW_MUFI_DIGI_PROFILE", default_profile).strip().lower()
    if profile == "orig":
        return "orig"
    if profile not in ("tb23", "ti18"):
        raise ValueError(f"Unsupported SNDSW_MUFI_DIGI_PROFILE={profile!r}; use 'tb23', 'ti18', or 'orig'")

    sf = c.Scifi
    for key, val in _build_scifi_v5_conf_dict(profile).items():
        setattr(sf, key, val)
    return profile


def apply_scifi_digi_v5_to_det(scifi_det, default_profile="ti18"):
    """Apply tuned SciFi v5 parameters directly to a C++ Scifi detector instance."""
    import ROOT
    profile = os.environ.get("SNDSW_MUFI_DIGI_PROFILE", default_profile).strip().lower()
    if profile == "orig":
        return "orig"
    if profile not in ("tb23", "ti18"):
        raise ValueError(f"Unsupported SNDSW_MUFI_DIGI_PROFILE={profile!r}; use 'tb23', 'ti18', or 'orig'")

    for key, val in _build_scifi_v5_conf_dict(profile).items():
        par_name = ROOT.TString(f"Scifi/{key}")
        if isinstance(val, str):
            scifi_det.SetConfPar(par_name, ROOT.TString(val))
        else:
            scifi_det.SetConfPar(par_name, float(val))
    return profile
