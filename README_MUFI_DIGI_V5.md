# MuFilter `v5` Digitization Models (TB23 & TI18)

Branch `mufi-digi-tb23-ti18-v5` stores the physical time-domain SiPM + TOFPET2C MuFilter digitization model (`v5`) calibrated separately against 2023 CERN H6/H8 testbeam (`TB23`) and LHC TI18 physics (`TI18`) data.

## Configuration & Parameter Files

| Target | Geometry Config | Parameter JSON | C++ Header Snapshot | Default Run Conditions |
| --- | --- | --- | --- | --- |
| **TB23 (`v5`)** | `geometry/sndLHC_HXgeom_config.py` (`--testbeam2023`) | `geometry/mufi_digi_params_tb23_v5.json`, `geometry/scifi_digi_params_tb23_v5.json` | `shipLHC/MuFilterTunedParams_tb23_v5.h` | `run_100678` (160 GeV $\mu^-$) & `run_100653` (300 GeV $\pi^-$); uniform air US coupling; `g_Q=3.65` in US3; short US SiPMs skipped; SciFi `v_over=3.808 V`, `k_opt=0.481`, `qdcMaxScale=0.066`, `cmPedAlpha=0.055`, channel `1101097` masked |
| **TI18 (`v5`)** | `geometry/sndLHC_TI18geom_config.py` (default `run_simSND.py`) | `geometry/mufi_digi_params_ti18_v5.json`, `geometry/mufi_digi_perch_ti18_v5.json`, `geometry/scifi_digi_params_ti18_v5.json` | `shipLHC/MuFilterTunedParams_ti18_v5.h` | `run_011675` / TI18 SciFi cal (`run_006640` PMU + 24k `mc_inc_1x` + Wall-5 + Target MuonDIS); `tauInNs=5.0 ns`, `gainT=960`, `eventWindowNs=25 ns`, `vetoRequireT2=1` (`t1Delay=6 ns`), `DS_V` (`att=300 cm`, `refl=0.90`), `US` small SiPMs (`v_over_small=6.67 V`), `1,624` PMU `r_ch` scales; SciFi `v_over=3.808 V`, `k_opt=0.613`, `qdcMaxScale=0.087`, `tauInNs=5.75 ns`, `cmPedAlpha=0.0365` |

All tuned MuFilter and SciFi parameters are applied centrally by `geometry/mufi_digi_v5_presets.py` (`apply_mufi_digi_v5(c, default_profile=...)`, `apply_scifi_digi_v5(...)`, and `*_to_det` at digitization runtime in `shipLHC/run_digiSND.py`).

## Switching Between Models

1. **Automatic via geometry config (recommended):**
   - `run_simSND.py --testbeam2023` loads `sndLHC_HXgeom_config.py` $\rightarrow$ **`tb23`** profile automatically.
   - Standard TI18 simulation (`run_simSND.py` without `--testbeam*`) loads `sndLHC_TI18geom_config.py` $\rightarrow$ **`ti18`** profile automatically.
2. **Runtime override via environment variable:**
   ```bash
   export SNDSW_MUFI_DIGI_PROFILE=ti18   # force TI18 v5 parameters
   export SNDSW_MUFI_DIGI_PROFILE=tb23   # force TB23 v5 parameters
   export SNDSW_MUFI_DIGI_PROFILE=orig   # bypass v5 preset overrides (baseline config)
   ```
3. **Key differences in C++ parameterization (`MuFilterHit.cxx`, `TOFPET.h`, `DigiTaskSND.cxx`):**
   - `TOFPET` adds `qdcOffset` (applied after saturation/noise) and optional `qdcNomRange_LSB` (hardware $d - f_{\text{QDC}}$ plateau span when `qdc_cal.csv` is not loaded).
   - `DigiTaskSND::digitizeMuFilter` computes per-plane prompt exit photon sums ($t - t_0 \le 25\text{ ns}$) when `TOFPETCmLoadAlphaUs > 0` or `TOFPETCmLoadAlphaDs > 0` and passes them to `MuFilterHit` to model common-mode TIA gain droop ($g_T^{\text{eff}} = 3000/(1+\alpha_{\text{CM}} N_{\text{ph,plane}})$).
   - `MuFilterHit` reads per-plane `TOFPETQDCMaxScale*`, `OpticalScale*` (including `OpticalScaleVetoPl0/1`, `OpticalScaleUsSmall`, `OpticalScaleDsHPl0..2`), per-group `QdcOffset*`, `SkipShortUs`, and `MaskedChannels`.
   - `Scifi::GetSiPM()` / `TOFPET::FromScifiConfig()` / `DigiTaskSND::digitizeScifi()` (`Scifi/UseWaveformV5=1`) run the time-domain waveform + S13552 `tau_rec=27.36 ns` + adjacent-strip ASIC crosstalk (`SiPMPXtalkAdj`) + 128-ch chip loading (`TOFPETCmLoadAlpha`, `SiPMVOverDroopAlpha`) + post-window 64-ch ASIC baseline droop/noise (`TOFPETCmPedAlpha`, `TOFPETCmNoiseAlpha`).
