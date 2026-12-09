#pragma once

// AK8 jet mass scale (JMS) and resolution (JMR) variations for DNN-regressed masses.
//
// JMAR recommendation for DNN-regressed masses (ParticleNet / GlobalParT mass regressions):
// no central JMS or JMR correction, conservative uncertainties of 2% (JMS) and 3% (JMR).
// https://cms-jme-jmar.docs.cern.ch/recommendations/jet-mass/
// Supporting Run 2 study: L. Giannini, JMAR meeting 22 April 2024 ("PNet W MD tagger and PNet
// mass calibration for VBS VVH in Run 2 UL"). There the scale template is m x (1 +- s) and the
// resolution template is a Gaussian relative smearing of m (up), with the nominal as down.
//
// Only the mass of the four-vector changes: pt, eta and phi are kept. The regressed mass is
// FatJet_mass x FatJet_particleNet_massCorr, so a relative shift of FatJet_mass is the same
// relative shift of the regressed mass.

#include <cmath>
#include <cstdint>

#include "corrections.h"

namespace correction {

    namespace fatjet_mass {

        // splitmix64: a portable 64-bit mixer, so the smearing does not depend on the
        // standard library's distribution implementation or on the node.
        inline uint64_t mix64(uint64_t x) {
            x += 0x9E3779B97F4A7C15ULL;
            x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
            return x ^ (x >> 31);
        }

        // Uniform in (0, 1), never 0 (53 random bits).
        inline double toUnit(uint64_t x) { return (static_cast<double>(x >> 11) + 0.5) * 0x1.0p-53; }

        // Standard normal number fixed by (run, lumi, event, jet index): the same in every
        // tree, job and re-run of the same event.
        inline double gaussian(uint32_t run, uint32_t lumi, uint64_t event, size_t jet_index) {
            static constexpr uint64_t salt = 0x4A4D52534D454152ULL;  // "JMRSMEAR"
            uint64_t h = mix64(salt ^ event);
            h = mix64(h ^ (static_cast<uint64_t>(run) << 32 | lumi));
            h = mix64(h ^ static_cast<uint64_t>(jet_index));
            const double u1 = toUnit(h);
            const double u2 = toUnit(mix64(h));
            return std::sqrt(-2. * std::log(u1)) * std::cos(2. * M_PI * u2);
        }

        inline RVecLV scaleMass(const RVecLV& p4, double factor) {
            RVecLV out(p4.size());
            for (size_t i = 0; i < p4.size(); ++i)
                out[i] = LorentzVectorM(p4[i].pt(), p4[i].eta(), p4[i].phi(), p4[i].mass() * factor);
            return out;
        }

        // m -> m x (1 + width x N(0, 1)), the factor clipped at 0.
        inline RVecLV smearMass(const RVecLV& p4, double width, uint32_t run, uint32_t lumi, uint64_t event) {
            RVecLV out(p4.size());
            for (size_t i = 0; i < p4.size(); ++i) {
                const double factor = std::max(0., 1. + width * gaussian(run, lumi, event, i));
                out[i] = LorentzVectorM(p4[i].pt(), p4[i].eta(), p4[i].phi(), p4[i].mass() * factor);
            }
            return out;
        }

    }  // namespace fatjet_mass

}  // namespace correction
