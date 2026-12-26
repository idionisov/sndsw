"""Shared loader for validated v5 MuFilter digitization presets (TB23 and TI18)."""

import json
import os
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


def apply_mufi_digi_v5(c, default_profile="ti18"):
    """Apply tuned MuFilter v5 parameters to a ConfigRegistry geometry config.

    Respects optional env override SNDSW_MUFI_DIGI_PROFILE in {'tb23', 'ti18', 'orig'}.
    """
    profile = os.environ.get("SNDSW_MUFI_DIGI_PROFILE", default_profile).strip().lower()
    if profile == "orig":
        return "orig"
    if profile not in ("tb23", "ti18"):
        raise ValueError(f"Unsupported SNDSW_MUFI_DIGI_PROFILE={profile!r}; use 'tb23', 'ti18', or 'orig'")

    payload = load_v5_preset(profile)
    p = payload["tuned_params"]
    mf = c.MuFilter

    # Fixed hardware / waveform TOFPET2 parameters
    mf.TOFPETClockMHz = 160.0
    mf.TOFPETGainT = 3000.0
    mf.TOFPETGainE = 300.0
    mf.TOFPETVetoGainQ = 2.50
    mf.TOFPETUsGainQ = 2.50
    mf.TOFPETDsGainQ = 2.50
    mf.TOFPETUs4GainQ = 3.65 if profile == "tb23" else 2.50
    mf.TOFPETQDCIntgCycles = 25
    mf.TOFPETDeadTimeNs = 100.0 * u.ns
    mf.TOFPETEventWindowNs = 100.0 * u.ns
    mf.TOFPETTauRecNs = float(p["tauRecNs"]) * u.ns
    mf.TOFPETTauInNs = float(p.get("tauInNs", 52.0)) * u.ns
    mf.TOFPETLsbThrT1mV = 4.468
    mf.TOFPETLsbThrT2mV = 13.026
    mf.TOFPETLsbThrEmV = 13.026
    mf.TOFPETVSatMv = 400.0
    mf.TOFPETQdcBaseLsbPC = 9.0
    mf.TOFPETMaskSatLimit = 0.95
    mf.TOFPETAllowNegativeQDC = 1

    if profile == "tb23":
        mf.TOFPETThrT1mV = 143.0
        mf.TOFPETThrT2mV = 195.4
        mf.TOFPETThrEmV = 195.4
        for pl in range(5):
            setattr(mf, f"Upstream{pl}HasGelLeft", 0)
            setattr(mf, f"Upstream{pl}HasGelRight", 0)
        mf.SkipShortUs = 1
        mf.SiPMVOverSmall = float(p["v_over"])
    else:
        mf.TOFPETThrT1mV = 134.04
        mf.TOFPETThrT2mV = 195.39
        mf.TOFPETThrT1UsMv = 134.04
        mf.TOFPETThrT2UsMv = 130.26
        mf.TOFPETThrEmV = 130.26
        mf.SkipShortUs = 0
        mf.SiPMVOverSmall = float(p["v_over_small"])

    # Tuned SiPM, electronic noise, saturation & common-mode droop
    mf.SiPMVOver = float(p["v_over"])
    mf.SiPMGainScale = 1.0
    mf.TOFPETVNoiseTmV = float(p["vNoiseT_mV"])
    mf.TOFPETQdcRmsLSB = float(p["qdcRMS_LSB"])
    mf.TOFPETCmLoadAlphaUs = float(p["cmLoadAlpha_us"])
    mf.TOFPETCmLoadAlphaDs = float(p["cmLoadAlpha_ds"])
    mf.TOFPETQDCMaxScaleUs = float(p["qdcMaxScale_us"])
    mf.TOFPETQDCMaxScaleUs01 = float(p["qdcMaxScale_us01"])
    mf.TOFPETQDCMaxScaleUs2 = float(p["qdcMaxScale_us2"])
    mf.TOFPETQDCMaxScaleUs3 = float(p["qdcMaxScale_us3"])
    mf.TOFPETQDCMaxScaleUs4 = float(p["qdcMaxScale_us4"])
    mf.TOFPETQDCMaxScaleDsH = float(p["qdcMaxScale_dsh"])
    mf.TOFPETQDCMaxScaleDsV = float(p["qdcMaxScale_dsv"])
    mf.TOFPETQDCMaxScaleVt = float(p.get("qdcMaxScale_vt", p["qdcMaxScale_us01"]))
    for key, val in _NOMINAL_QDC_SPAN[profile].items():
        setattr(mf, key, val)

    # Half-plane / subsystem optical couplings & QDC pedestal/static-cal offsets
    for pl in range(5):
        for side_json, side_cfg in (("L", "Left"), ("R", "Right")):
            setattr(mf, f"OpticalScaleUsPl{pl}{side_cfg}", float(p[f"k_us_pl{pl}_{side_json}"]))
            setattr(mf, f"QdcOffsetUsPl{pl}{side_cfg}", float(p[f"off_us_pl{pl}_{side_json}"]))

    if "k_us_sm" in p:
        mf.OpticalScaleUsSmall = float(p["k_us_sm"])
        mf.QdcOffsetUsSmall = float(p["off_us_sm"])

    if "k_vt0" in p:
        for pl in (0, 1):
            setattr(mf, f"OpticalScaleVetoPl{pl}", float(p[f"k_vt{pl}"]))
            setattr(mf, f"QdcOffsetVt{pl}", float(p[f"off_vt{pl}"]))
        mf.OpticalScaleVeto = float(0.5 * (p["k_vt0"] + p["k_vt1"]))

    if "k_dsh_pl0" in p:
        for pl in range(3):
            setattr(mf, f"OpticalScaleDsHPl{pl}", float(p[f"k_dsh_pl{pl}"]))
            setattr(mf, f"QdcOffsetDsHPl{pl}", float(p[f"off_dsh_pl{pl}"]))
        mf.OpticalScaleDsH = float(p["k_dsh_pl1"])
        mf.QdcOffsetDsH = float(p["off_dsh_pl1"])
    else:
        mf.OpticalScaleDsH = float(p["k_dsh"])
        mf.QdcOffsetDsH = float(p["off_dsh"])

    mf.OpticalScaleDsV = float(p["k_dsv"])
    mf.QdcOffsetDsV = float(p["off_dsv"])

    dead = payload.get("dead_non_sm_channels", [])
    mf.MaskedChannels = ",".join(f"{int(d)}:{int(ch)}" for d, ch in dead)
    return profile
