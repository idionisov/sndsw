#include "ScifiFiber.h"
#include "Scifi.h"
#include "ShipUnit.h"
#include "TRandom.h"

#include <algorithm>
#include <cmath>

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

// Closed-form cylindrical skew-ray trapping fraction averaged uniformly over core cross-section
Double_t skewTrappingFraction(Double_t sinAlpha, Double_t cosTc)
{
    if (sinAlpha <= cosTc)
        return 1.0;
    const Double_t ratio = cosTc / sinAlpha;
    return (2.0 / kPi) * (std::asin(ratio) - ratio * std::sqrt(std::max(0., 1.0 - ratio * ratio)));
}
}  // namespace

Double_t ScifiFiber::CoreToChannelFactor() const
{
    if (channelWidth <= 0. || rCore <= 0.)
        return 1.0;
    return std::min(1.0, (2.0 * rCore) / channelWidth);
}

ScifiFiber ScifiFiber::FromConfig(const Scifi& det)
{
    ScifiFiber f;
    f.length          = det.GetConfParOr("Scifi/fiber_length", 39.0f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    f.rCore           = det.GetConfParOr("Scifi/scintcore_rmax", 0.011f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    f.rClad1          = det.GetConfParOr("Scifi/clad1_rmax", 0.01175f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    f.rClad2          = det.GetConfParOr("Scifi/clad2_rmax", 0.0125f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    f.channelWidth    = det.GetConfParOr("Scifi/channel_width", 0.025f * Float_t(ShipUnit::cm)) / ShipUnit::cm;

    f.nScint          = det.GetConfParOr("Scifi/ScintRefractiveIndex", 1.59f);
    f.nClad2          = det.GetConfParOr("Scifi/Clad2RefractiveIndex", 1.42f);
    f.nEnd            = det.GetConfParOr("Scifi/EndRefractiveIndex", 1.00f);
    f.nSiPM           = det.GetConfParOr("Scifi/SiPMRefractiveIndex", 1.57f);
    f.attLength       = det.GetConfParOr("Scifi/BulkAttenuationLength", 467.0f * Float_t(ShipUnit::cm)) / ShipUnit::cm;
    f.lightYield      = det.GetConfParOr("Scifi/ScintLightYield", 8000.0f / Float_t(ShipUnit::MeV)) * ShipUnit::MeV;

    f.wallReflectivity = det.GetConfParOr("Scifi/WallReflectivity", 0.99961f);
    f.scintRiseTime   = det.GetConfParOr("Scifi/ScintRiseTime", 0.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    f.scintDecayTime  = det.GetConfParOr("Scifi/ScintDecayTime", 2.8f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    return f;
}

ScifiTransportResult ScifiFiber::Transport(Double_t distCm, Double_t visibleEnergyMeV) const
{
    ScifiTransportResult res;
    if (visibleEnergyMeV <= 0. || nScint <= 0. || attLength <= 0.)
        return res;

    const Double_t d = std::max(0., distCm);
    const Double_t ratioClad = std::min(1.0, nClad2 / nScint);
    const Double_t cosTc = std::sqrt(1.0 - ratioClad * ratioClad);
    const Double_t vMat = kSpeedOfLightCmNs / nScint;
    const Bool_t useWallLoss = (wallReflectivity > 0. && wallReflectivity < 1.0 && rCore > 0.);
    Double_t logRWall = 0.;
    if (useWallLoss) {
        logRWall = std::log(wallReflectivity);
    }

    constexpr Int_t nBins = 256;
    constexpr Int_t nU = 16;
    constexpr Int_t nPhi = 16;
    const Double_t dMu = 1.0 / nBins;

    Double_t sumW = 0.;
    Double_t sumWT = 0.;
    Double_t sumWT2 = 0.;

    for (Int_t i = 0; i < nBins; ++i) {
        const Double_t mu = (i + 0.5) * dMu;
        const Double_t sinAlpha = std::sqrt(std::max(0., 1.0 - mu * mu));

        const Double_t T12 = fresnelTransmission(nScint, nEnd, mu);
        if (T12 <= 0.)
            continue;

        Double_t T = T12;
        if (nSiPM > 0.) {
            const Double_t sinTt = (nScint / nEnd) * sinAlpha;
            const Double_t cosTt = std::sqrt(std::max(0., 1.0 - sinTt * sinTt));
            T *= fresnelTransmission(nEnd, nSiPM, cosTt);
            if (T <= 0.)
                continue;
        }

        Double_t fEff = 0.;
        if (!useWallLoss || d <= 0.) {
            fEff = skewTrappingFraction(sinAlpha, cosTc);
        } else {
            const Double_t tanAlpha = sinAlpha / mu;
            Double_t acc = 0.;
            for (Int_t iu = 0; iu < nU; ++iu) {
                const Double_t u = (iu + 0.5) / nU;
                for (Int_t ip = 0; ip < nPhi; ++ip) {
                    const Double_t phi = (ip + 0.5) * (0.5 * kPi) / nPhi;
                    const Double_t s = std::sin(phi);
                    const Double_t s2 = u * s * s;
                    if (sinAlpha * std::sqrt(std::max(0., 1.0 - s2)) <= cosTc) {
                        const Double_t chord = 2.0 * rCore * std::sqrt(std::max(1e-6, 1.0 - s2));
                        const Double_t nBounces = d * tanAlpha / chord;
                        acc += std::exp(nBounces * logRWall);
                    }
                }
            }
            fEff = acc / (nU * nPhi);
        }
        if (fEff <= 0.)
            continue;

        const Double_t wFwd = 0.5 * fEff * T * std::exp(-d / (attLength * mu)) * dMu;
        const Double_t dtFwd = d / (vMat * mu);
        sumW += wFwd;
        sumWT += wFwd * dtFwd;
        sumWT2 += wFwd * dtFwd * dtFwd;
    }

    res.nExit = visibleEnergyMeV * lightYield * sumW * CoreToChannelFactor();
    if (sumW > 0.) {
        const Double_t meanOpt = sumWT / sumW;
        const Double_t varOpt = std::max(0., sumWT2 / sumW - meanOpt * meanOpt);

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

Double_t ScifiFiber::SampleScintTime() const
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
