#include "MuFilterBar.h"
#include "MuFilter.h"
#include "ShipUnit.h"
#include "FairLogger.h"
#include "TRandom.h"

#include <algorithm>
#include <cmath>
#include <string>

namespace {
constexpr Double_t kSpeedOfLightCmNs = 29.9792458;
constexpr Double_t kPi = 3.14159265358979323846;

Double_t fresnelTransmission(Double_t n1, Double_t n2, Double_t mu)
{
    if (n1 <= 0. || n2 <= 0. || mu <= 0.)
        return 0.;
    const Double_t sinAlpha = std::sqrt(std::max(0., 1.0 - mu * mu));
    const Double_t sinTt = (n1 / n2) * sinAlpha;
    if (sinTt >= 1.0)
        return 0.;
    const Double_t cosTt = std::sqrt(1.0 - sinTt * sinTt);
    const Double_t rs = (n1 * mu - n2 * cosTt) / (n1 * mu + n2 * cosTt);
    const Double_t rp = (n1 * cosTt - n2 * mu) / (n1 * cosTt + n2 * mu);
    return 1.0 - 0.5 * (rs * rs + rp * rp);
}
}

MuFilterBar MuFilterBar::FromDetID(const MuFilter& det, Int_t detID)
{
    MuFilterBar bar;
    bar.detID = detID;
    bar.subsystem = static_cast<Int_t>(std::floor(detID / 10000.)) - 1;
    bar.nSiPMs = const_cast<MuFilter&>(det).GetnSiPMs(detID);
    bar.nSides = const_cast<MuFilter&>(det).GetnSides(detID);

    // Dimensions from active geometry config (TI18 vs TB23)
    if (bar.subsystem == 0) {
        if (detID >= 12000) {
            bar.length    = det.GetConfParOr("MuFilter/Veto3BarY", 0.f) / ShipUnit::cm;
            bar.width     = det.GetConfParOr("MuFilter/Veto3BarX", 0.f) / ShipUnit::cm;
            bar.thickness = det.GetConfParOr("MuFilter/Veto3BarZ", 0.f) / ShipUnit::cm;
        } else {
            bar.length    = det.GetConfParOr("MuFilter/VetoBarX", 0.f) / ShipUnit::cm;
            bar.width     = det.GetConfParOr("MuFilter/VetoBarY", 0.f) / ShipUnit::cm;
            bar.thickness = det.GetConfParOr("MuFilter/VetoBarZ", 0.f) / ShipUnit::cm;
        }
    } else if (bar.subsystem == 1) {
        bar.length    = det.GetConfParOr("MuFilter/UpstreamBarX", 0.f) / ShipUnit::cm;
        bar.width     = det.GetConfParOr("MuFilter/UpstreamBarY", 0.f) / ShipUnit::cm;
        bar.thickness = det.GetConfParOr("MuFilter/UpstreamBarZ", 0.f) / ShipUnit::cm;
    } else if (bar.subsystem == 2) {
        if (detID % 1000 > 59) {
            bar.length    = det.GetConfParOr("MuFilter/DownstreamBarY_ver", 0.f) / ShipUnit::cm;
            bar.width     = det.GetConfParOr("MuFilter/DownstreamBarX_ver", 0.f) / ShipUnit::cm;
            bar.thickness = det.GetConfParOr("MuFilter/DownstreamBarZ_ver", 0.f) / ShipUnit::cm;
        } else {
            bar.length    = det.GetConfParOr("MuFilter/DownstreamBarX", 0.f) / ShipUnit::cm;
            bar.width     = det.GetConfParOr("MuFilter/DownstreamBarY", 0.f) / ShipUnit::cm;
            bar.thickness = det.GetConfParOr("MuFilter/DownstreamBarZ", 0.f) / ShipUnit::cm;
        }
    } else {
        LOG(FATAL) << "MuFilterBar::FromDetID: unknown subsystem for detID " << detID;
    }

    // Optical constants (fall back to EJ-200 defaults if omitted)
    bar.nScint     = det.GetConfParOr("MuFilter/ScintRefractiveIndex", 1.58f);
    bar.nAir       = det.GetConfParOr("MuFilter/AirRefractiveIndex", 1.00f);
    bar.attLength  = det.GetConfParOr("MuFilter/BulkAttenuationLength", 380.0f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    bar.lightYield = det.GetConfParOr("MuFilter/ScintLightYield", 10000.0f / Float_t(ShipUnit::MeV)) * ShipUnit::MeV;

    const Double_t nGel = det.GetConfParOr("MuFilter/GelRefractiveIndex", 1.46f);
    const Double_t nAir = det.GetConfParOr("MuFilter/AirRefractiveIndex", 1.00f);
    bar.nSiPM = det.GetConfParOr("MuFilter/SiPMRefractiveIndex", 1.57f);

    // Per-plane, per-end gel flags (TI18 defaults)
    const Int_t plane = (detID / 1000) % 10;
    Bool_t hasGelL = kTRUE;
    Bool_t hasGelR = kTRUE;
    if (bar.subsystem == 0) {
        if (plane >= 2) {
            hasGelL = (det.GetConfParIOr("MuFilter/Veto3HasGelLeft", 0) != 0);
            hasGelR = kFALSE;
        } else {
            hasGelL = (det.GetConfParIOr("MuFilter/VetoHasGelLeft", 1) != 0);
            hasGelR = (det.GetConfParIOr("MuFilter/VetoHasGelRight", 1) != 0);
        }
    } else if (bar.subsystem == 1) {
        Int_t defL = 0;
        if (plane == 1 || plane == 3 || plane == 4) {
            defL = 1;
        }
        Int_t defR = 0;
        if (plane == 0 || plane == 2) {
            defR = 1;
        }
        const std::string pStr = std::to_string(plane);
        hasGelL = (det.GetConfParIOr(("MuFilter/Upstream" + pStr + "HasGelLeft").c_str(), defL) != 0);
        hasGelR = (det.GetConfParIOr(("MuFilter/Upstream" + pStr + "HasGelRight").c_str(), defR) != 0);
    } else if (bar.subsystem == 2) {
        hasGelL = (det.GetConfParIOr("MuFilter/DownstreamHasGelLeft", 0) != 0);
        hasGelR = (det.GetConfParIOr("MuFilter/DownstreamHasGelRight", 0) != 0);
    }

    bar.hasGelLeft = hasGelL;
    if (hasGelL) {
        bar.nEndLeft = nGel;
    } else {
        bar.nEndLeft = nAir;
    }
    if (bar.nSides > 1) {
        bar.hasGelRight = hasGelR;
    } else {
        bar.hasGelRight = kFALSE;
    }
    if (bar.hasGelRight) {
        bar.nEndRight = nGel;
    } else {
        bar.nEndRight = nAir;
    }

    if (bar.subsystem == 0) {
        bar.wallReflectivity = det.GetConfParOr("MuFilter/VetoWallReflectivity", 0.9902f);
        if (plane >= 2) {
            bar.farMirrorRefl = det.GetConfParOr("MuFilter/Veto3FarMirrorReflectivity", 1.00f);
        } else {
            bar.farMirrorRefl = det.GetConfParOr("MuFilter/Veto12FarMirrorReflectivity", 0.53f);
        }
    } else if (bar.subsystem == 1) {
        bar.wallReflectivity = det.GetConfParOr("MuFilter/UpstreamWallReflectivity", 0.9987f);
        bar.farMirrorRefl = det.GetConfParOr("MuFilter/UpstreamFarMirrorReflectivity", 0.0f);
    } else if (bar.subsystem == 2) {
        bar.wallReflectivity = det.GetConfParOr("MuFilter/DownstreamWallReflectivity", 0.9956f);
        if (detID % 1000 > 59) {
            bar.farMirrorRefl = det.GetConfParOr("MuFilter/DownstreamVFarMirrorReflectivity", 0.90f);
            bar.attLength = det.GetConfParOr("MuFilter/DsVAttenuationLength", bar.attLength * Float_t(ShipUnit::cm)) / ShipUnit::cm;
        } else {
            bar.farMirrorRefl = det.GetConfParOr("MuFilter/DownstreamHFarMirrorReflectivity", 0.40f);
        }
    }
    bar.nRoundTrips = det.GetConfParIOr("MuFilter/OpticalRoundTrips", 3);
    bar.scintRiseTime  = det.GetConfParOr("MuFilter/ScintRiseTime", 0.9f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    bar.scintDecayTime = det.GetConfParOr("MuFilter/ScintDecayTime", 2.1f * Float_t(ShipUnit::ns)) / ShipUnit::ns;

    const Double_t vOverNominal = det.GetConfParOr("MuFilter/SiPMVOver", 2.7f);
    const Double_t vOverSmall   = det.GetConfParOr("MuFilter/SiPMVOverSmall", 5.0f); // S14160-3010PS, nominal placeholder (small SiPMs are not used)
    const Double_t vOverSpread  = det.GetConfParOr("MuFilter/SiPMVOverSpread", 0.05f); // ~0.1 V typ. p-p

    // Deterministic per-channel Gaussian N(0, 1) keyed on (detID, side, ch) so global gRandom stays untouched
    auto detGaus = [](Int_t detIdVal, Int_t sideVal, Int_t chVal) -> Double_t {
        ULong64_t z = (static_cast<ULong64_t>(static_cast<UInt_t>(detIdVal)) << 16)
                    ^ (static_cast<ULong64_t>(sideVal & 0xFF) << 8)
                    ^ static_cast<ULong64_t>(chVal & 0xFF);
        auto nextU = [&z]() -> Double_t {
            z += 0x9E3779B97F4A7C15ULL;
            ULong64_t x = z;
            x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
            x = x ^ (x >> 31);
            return std::max(1e-12, static_cast<Double_t>(x >> 11) * (1.0 / 9007199254740992.0));
        };
        const Double_t u1 = nextU();
        const Double_t u2 = nextU();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    };

    auto populateSiPMs = [&](std::vector<SiPM>& vec, Int_t sideIdx, Bool_t hasGel, Double_t nCoupling) {
        vec.clear();
        vec.reserve(std::max(0, bar.nSiPMs));
        for (Int_t j = 0; j < bar.nSiPMs; ++j) {
            const Bool_t isSmall = (bar.subsystem == 1 && (j == 2 || j == 5));
            SiPM s;
            if (isSmall) {
                s = SiPM::MakeS14160_3010PS(vOverSmall); // 3x3 mm^2, 10 um pitch
            } else {
                s.area = 0.36;    // 6x6 mm^2 large [cm^2]
                s.nCells = 14331; // S14160/S14161-6050HS
            }
            s.channelIndex = j;
            if (bar.nSiPMs > 1) {
                s.posAlongEnd = (static_cast<Double_t>(j) + 0.5 - 0.5 * bar.nSiPMs) * (bar.width / bar.nSiPMs);
            } else {
                s.posAlongEnd = 0.;
            }
            s.hasGel = hasGel;
            s.nCoupling = nCoupling;
            Double_t vCh = isSmall ? vOverSmall : vOverNominal;
            if (vOverSpread > 0.) {
                vCh += vOverSpread * detGaus(detID, sideIdx, j);
            }
            s.SetVOver(std::max(0.5, vCh));
            vec.push_back(s);
        }
    };

    populateSiPMs(bar.leftSiPMs, 0, bar.hasGelLeft, bar.nEndLeft);
    if (bar.nSides > 1)
        populateSiPMs(bar.rightSiPMs, 1, bar.hasGelRight, bar.nEndRight);

    return bar;
}

LightTransportResult MuFilterBar::Transport(Double_t distCm, Double_t visibleEnergyMeV, Bool_t isRightEnd) const
{
    LightTransportResult res;
    if (visibleEnergyMeV <= 0. || nScint <= 0. || attLength <= 0.)
        return res;

    const Double_t d = std::max(0., distCm);
    if (length > 0. && d <= length) {
        if (fLUTLeft.empty() || fLUTLength != length || fLUTWallR != wallReflectivity || fLUTFarR != farMirrorRefl
            || fLUTAttLen != attLength || fLUTRoundTrips != nRoundTrips) {
            constexpr Int_t nGrid = 101;
            fLUTLeft.resize(nGrid);
            fLUTRight.resize(nGrid);
            for (Int_t i = 0; i < nGrid; ++i) {
                const Double_t di = (static_cast<Double_t>(i) / (nGrid - 1)) * length;
                fLUTLeft[i] = TransportExact(di, kFALSE);
                if (nSides > 1) {
                    fLUTRight[i] = TransportExact(di, kTRUE);
                }
            }
            fLUTLength = length;
            fLUTWallR = wallReflectivity;
            fLUTFarR = farMirrorRefl;
            fLUTAttLen = attLength;
            fLUTRoundTrips = nRoundTrips;
        }
        const std::vector<LightTransportResult>* lut = &fLUTLeft;
        if (isRightEnd && !fLUTRight.empty()) {
            lut = &fLUTRight;
        }
        const Double_t pos = (d / length) * static_cast<Double_t>(lut->size() - 1);
        const Int_t i0 = std::min(static_cast<Int_t>(pos), static_cast<Int_t>(lut->size()) - 2);
        const Double_t frac = pos - i0;
        const LightTransportResult& r0 = (*lut)[i0];
        const LightTransportResult& r1 = (*lut)[i0 + 1];
        res.nExit = visibleEnergyMeV * (r0.nExit + frac * (r1.nExit - r0.nExit));
        res.meanTransitTime = r0.meanTransitTime + frac * (r1.meanTransitTime - r0.meanTransitTime);
        res.timeDispersion = r0.timeDispersion + frac * (r1.timeDispersion - r0.timeDispersion);
        res.directTimeSpread = r0.directTimeSpread + frac * (r1.directTimeSpread - r0.directTimeSpread);
        return res;
    }

    res = TransportExact(d, isRightEnd);
    res.nExit *= visibleEnergyMeV;
    return res;
}

LightTransportResult MuFilterBar::TransportExact(Double_t distCm, Bool_t isRightEnd) const
{
    LightTransportResult res;
    const Double_t d = std::max(0., distCm);
    Double_t nOut;
    Double_t nFar;
    if (isRightEnd) {
        nOut = nEndRight;
        nFar = nEndLeft;
    } else {
        nOut = nEndLeft;
        nFar = nEndRight;
    }
    const Bool_t includeFarReflection = (length > 0. && (farMirrorRefl >= 0. || nFar > 0.));
    Double_t dBwd = 0.;
    if (includeFarReflection) {
        dBwd = 2.0 * std::max(0., length - d) + d;
    }
    const Double_t ratioAir = std::min(1.0, nAir / nScint);
    const Double_t cosTc = std::sqrt(1.0 - ratioAir * ratioAir);
    const Double_t vMat = kSpeedOfLightCmNs / nScint;
    const Bool_t useWallLoss = (wallReflectivity > 0. && wallReflectivity < 1.0 && width > 0. && thickness > 0.);
    Double_t logRWall = 0.;
    if (useWallLoss) {
        logRWall = std::log(wallReflectivity);
    }

    // 128-point midpoint quadrature over forward direction cosine mu = cos(alpha) in (0, 1]
    constexpr Int_t nBins = 128;
    constexpr Int_t nPhiBins = 16;
    const Double_t dMu = 1.0 / nBins;

    Double_t sumW = 0.;
    Double_t sumWT = 0.;
    Double_t sumWT2 = 0.;
    Double_t sumLate = 0.;
    Double_t sumDirect = 0.;
    Double_t sumDirectT = 0.;
    Double_t sumDirectT2 = 0.;

    for (Int_t i = 0; i < nBins; ++i) {
        const Double_t mu = (i + 0.5) * dMu;
        const Double_t sinAlpha = std::sqrt(std::max(0., 1.0 - mu * mu));

        // 3D rectangular-bar azimuthal trapping domain phi in [phi0, pi/2 - phi0]
        Double_t phi0 = 0.;
        Double_t fPhi = 0.;
        if (sinAlpha <= cosTc) {
            phi0 = 0.;
            fPhi = 1.0;
        } else if (sinAlpha < std::sqrt(2.0) * cosTc) {
            const Double_t arg = std::clamp(cosTc / sinAlpha, -1.0, 1.0);
            phi0 = std::acos(arg);
            fPhi = std::max(0., 1.0 - (4.0 / kPi) * phi0);
        }
        if (fPhi <= 0.)
            continue;

        const Double_t T12 = fresnelTransmission(nScint, nOut, mu);
        if (T12 <= 0.)
            continue;
        Double_t T = T12;
        if (nSiPM > 0.) {
            const Double_t sinTt = (nScint / nOut) * sinAlpha;
            const Double_t cosTt = std::sqrt(std::max(0., 1.0 - sinTt * sinTt));
            T *= fresnelTransmission(nOut, nSiPM, cosTt);
            if (T <= 0.)
                continue;
        }

        auto wallSurvival = [&](Double_t distPath) -> Double_t {
            if (!useWallLoss || distPath <= 0.)
                return fPhi;
            const Double_t span = 0.5 * kPi - 2.0 * phi0;
            const Double_t dPhi = span / nPhiBins;
            const Double_t tanAlpha = sinAlpha / mu;
            Double_t acc = 0.;
            for (Int_t j = 0; j < nPhiBins; ++j) {
                const Double_t phi = phi0 + (j + 0.5) * dPhi;
                const Double_t nBounces = distPath * tanAlpha * (std::cos(phi) / width + std::sin(phi) / thickness);
                acc += std::exp(nBounces * logRWall);
            }
            return (2.0 / kPi) * dPhi * acc;
        };

        const Double_t fEffFwd = wallSurvival(d);
        const Double_t wFwd = 0.5 * fEffFwd * T * std::exp(-d / (attLength * mu)) * dMu;
        const Double_t dtFwd = d / (vMat * mu);
        sumW += wFwd;
        sumWT += wFwd * dtFwd;
        sumWT2 += wFwd * dtFwd * dtFwd;
        sumDirect += wFwd;
        sumDirectT += wFwd * dtFwd;
        sumDirectT2 += wFwd * dtFwd * dtFwd;

        // Backward-emitted photons reflected off the far end (mirror or dielectric Fresnel)
        if (includeFarReflection) {
            Double_t rFar;
            if (farMirrorRefl >= 0.) {
                rFar = farMirrorRefl;
            } else {
                rFar = 1.0 - fresnelTransmission(nScint, nFar, mu);
            }
            if (rFar > 0.) {
                const Double_t fEffBwd = wallSurvival(dBwd);
                const Double_t wBwd = 0.5 * fEffBwd * rFar * T * std::exp(-dBwd / (attLength * mu)) * dMu;
                const Double_t dtBwd = dBwd / (vMat * mu);
                sumW += wBwd;
                sumWT += wBwd * dtBwd;
                sumWT2 += wBwd * dtBwd * dtBwd;

                // Light sent back by the readout end and returned by the far end. It arrives
                // several ns late, so it adds to the light yield but not to the timing sums.
                Double_t rTrips = 1.0;
                for (Int_t k = 1; k <= nRoundTrips; ++k) {
                    rTrips *= rFar * (1.0 - T);
                    const Double_t extra = 2.0 * k * length;
                    const Double_t late = wallSurvival(d + extra) * std::exp(-(d + extra) / (attLength * mu))
                                        + rFar * wallSurvival(dBwd + extra) * std::exp(-(dBwd + extra) / (attLength * mu));
                    sumLate += 0.5 * rTrips * T * late * dMu;
                }
            }
        }
    }

    res.nExit = lightYield * (sumW + sumLate);
    if (sumDirect > 0.) {
        const Double_t meanDirect = sumDirectT / sumDirect;
        res.directTimeSpread = std::sqrt(std::max(0., sumDirectT2 / sumDirect - meanDirect * meanDirect));
    }
    if (sumW > 0.) {
        const Double_t meanOpt = sumWT / sumW;
        const Double_t varOpt = std::max(0., sumWT2 / sumW - meanOpt * meanOpt);

        // Convolve with bi-exponential scintillator emission time (tau_R, tau_F)
        Double_t meanScint = 0.;
        Double_t varScint = 0.;
        if (scintDecayTime > 0.) {
            if (scintRiseTime > 0.) {
                const Double_t tau2 = (scintRiseTime * scintDecayTime) / (scintRiseTime + scintDecayTime);
                meanScint = scintDecayTime + tau2;
                varScint = scintDecayTime * scintDecayTime + tau2 * tau2;
            } else {
                meanScint = scintDecayTime;
                varScint = scintDecayTime * scintDecayTime;
            }
        }
        res.meanTransitTime = meanOpt + meanScint;
        res.timeDispersion = std::sqrt(varOpt + varScint);
    }
    return res;
}

std::vector<Double_t> MuFilterBar::ChannelIncidentPhotons(Double_t nExit, Bool_t isRightEnd) const
{
    const std::vector<SiPM>* sipms = &leftSiPMs;
    if (isRightEnd) {
        sipms = &rightSiPMs;
    }
    std::vector<Double_t> out(sipms->size(), 0.);
    const Double_t barArea = width * thickness;
    if (nExit <= 0. || barArea <= 0.)
        return out;
    for (size_t i = 0; i < sipms->size(); ++i)
        out[i] = nExit * ((*sipms)[i].area / barArea);
    return out;
}

Double_t MuFilterBar::SampleScintTime() const
{
    if (scintDecayTime <= 0.)
        return 0.;
    if (scintRiseTime <= 0.)
        return -scintDecayTime * std::log(std::max(1e-12, gRandom->Uniform()));
    while (true) {
        const Double_t t = -scintDecayTime * std::log(std::max(1e-12, gRandom->Uniform()));
        if (gRandom->Uniform() <= (1.0 - std::exp(-t / scintRiseTime)))
            return t;
    }
}

Double_t MuFilterBar::QuenchEnergyDeposit(Double_t edepMeV, Double_t dEdxMeVCm)
{
    if (edepMeV <= 0.) {
        return 0.;
    }
    const Double_t dedx = std::max(0., dEdxMeVCm);
    constexpr Double_t kB = 1.0 / 12.0;        // Birks constant [cm/MeV]
    constexpr Double_t etaEH = 0.853;          // Onsager geminate recombination
    constexpr Double_t dedx0 = 134.0;          // Onsager scale [MeV/cm]
    constexpr Double_t mipDEdx = 2.0;          // MIP normalisation [MeV/cm]
    const Double_t mipYield = (1.0 - etaEH * std::exp(-mipDEdx / dedx0)) / (1.0 + kB * mipDEdx);
    const Double_t yield = (1.0 - etaEH * std::exp(-dedx / dedx0)) / (1.0 + kB * dedx);
    return edepMeV * (yield / mipYield);
}

Double_t MuFilterBar::QuenchParticleDeposit(Double_t edepMeV, Int_t pdgCode, Double_t pMagGeV, Double_t pathCm)
{
    if (edepMeV <= 0.) {
        return 0.;
    }
    // Neutrons (2112) do not directly ionize; any Geant4 energy loss on a neutral step
    // represents below-cut nuclear recoil / non-ionizing kerma, heavily quenched in PVT.
    if (pdgCode == 2112) {
        return edepMeV * 0.05;
    }

    const Int_t apdg = std::abs(pdgCode);
    Double_t massGeV = 0.938272;
    Double_t absZ = 1.0;
    if (apdg == 11) {
        massGeV = 0.000511;
        absZ = 1.0;
    } else if (apdg == 13) {
        massGeV = 0.105658;
        absZ = 1.0;
    } else if (apdg == 211) {
        massGeV = 0.139570;
        absZ = 1.0;
    } else if (apdg == 321) {
        massGeV = 0.493677;
        absZ = 1.0;
    } else if (apdg == 2212) {
        massGeV = 0.938272;
        absZ = 1.0;
    } else if (apdg == 22) {
        massGeV = 0.000511;
        absZ = 1.0;
    } else if (apdg > 1000000000) {
        const Int_t z = (apdg / 10000) % 1000;
        const Int_t a = (apdg / 10) % 1000;
        absZ = std::max(1, z);
        massGeV = 0.9315 * std::max(1, a);
    }

    const Double_t p = std::max(0.0, pMagGeV);
    const Double_t beta = (massGeV > 0.0) ? (p / std::sqrt(p * p + massGeV * massGeV)) : 1.0;
    Double_t dedxPhys = 2.0 * absZ * absZ / std::pow(std::max(beta, 0.015), 1.7);
    dedxPhys = std::min(dedxPhys, absZ * absZ * 800.0);
    if (apdg == 11 || apdg == 22) {
        dedxPhys = std::max(dedxPhys, edepMeV / std::max(1e-3, pathCm));
    }
    constexpr Double_t kB_PVT = 0.0126; // EJ-200 / PVT Birks constant [cm/MeV]
    constexpr Double_t mipNorm = 1.0 + kB_PVT * 2.0;
    return edepMeV * (mipNorm / (1.0 + kB_PVT * dedxPhys));
}

Double_t MuFilterBar::ResolveVisibleEnergyMeV(Double_t edepMeV, Double_t g4VisibleMeV, Bool_t hasG4Visible,
                                              Int_t pdgCode, Double_t px, Double_t py, Double_t pz,
                                              Double_t barThicknessCm, Bool_t useParticleQuenching)
{
    if (!useParticleQuenching && hasG4Visible) {
        return g4VisibleMeV;
    }
    const Double_t pMag = std::sqrt(px * px + py * py + pz * pz);
    Double_t cosTheta = 1.0;
    if (pMag > 0.) {
        cosTheta = std::max(0.1, std::abs(pz) / pMag);
    }
    const Double_t pathCm = (barThicknessCm > 0.) ? (barThicknessCm / cosTheta) : 1.0;
    return QuenchParticleDeposit(edepMeV, pdgCode, pMag, pathCm);
}
