#pragma once

#include "corrections.h"

namespace correction {

    LorentzVectorM ShiftMet(const LorentzVectorM& met_p4, const std::vector<RVecLV>& p4_delta, bool debug) {
        if (debug) {
            std::string lvstring_met_original = LorentzVectorToString(met_p4, analysis::LVectorRepr::PxPyPtPhi);
            std::cout << "MET original = " << lvstring_met_original << std::endl;
        }
        LorentzVectorXYZ met_p4_shifted(met_p4);
        for (size_t collection_idx = 0; collection_idx < p4_delta.size(); ++collection_idx) {
            for (size_t obj_idx = 0; obj_idx < p4_delta.at(collection_idx).size(); ++obj_idx) {
                const auto delta_p4 = p4_delta.at(collection_idx).at(obj_idx);
                met_p4_shifted -= delta_p4;
                if (debug) {
                    std::string lvstring_delta = LorentzVectorToString(p4_delta.at(collection_idx).at(obj_idx),
                                                                       analysis::LVectorRepr::PxPyPtPhi);
                    std::string lvstring_met = LorentzVectorToString(met_p4, analysis::LVectorRepr::PxPyPtPhi);
                    std::string lvstring_met_shifted =
                        LorentzVectorToString(met_p4_shifted, analysis::LVectorRepr::PxPyPtPhi);
                    std::cout << " collection idx = " << collection_idx << " obj index = " << obj_idx
                              << " p4 delta = " << lvstring_delta << " met_p4 = " << lvstring_met << " met_p4 shifted "
                              << lvstring_met_shifted << std::endl;
                }
            }
        }
        if (debug) {
            std::string lvstring_met_shifted = LorentzVectorToString(met_p4_shifted, analysis::LVectorRepr::PxPyPtPhi);
            std::cout << "final MET shifted = " << lvstring_met_shifted << std::endl;
        }
        return LorentzVectorM(met_p4_shifted.pt(), 0., met_p4_shifted.phi(), 0.);
    }

    // Unclustered-energy variation: the analysis MET (met_p4, with the object corrections) shifted by
    // sign * (Up - Down) / 2 of the NanoAOD MET with the unclustered energy shifted up and down
    // ({MET}_{pt,phi}Unclustered{Up,Down}). In CMSSW the unclustered shift is antisymmetric, but for
    // PuppiMET the slimmer adds a Type-1 difference to both Up and Down, so (Up - nominal) can carry a
    // same-side offset of up to ~25 GeV. The half difference cancels it.
    // Events whose shifted inputs are not finite or have a negative pt (a NanoAOD anomaly in ~1e-5 of
    // 2022/2022EE MC, also in MET_covXX and DeepMET) keep met_p4: no unclustered shift for them.
    LorentzVectorM ShiftMetUnclustered(
        const LorentzVectorM& met_p4, float pt_up, float phi_up, float pt_down, float phi_down, int sign) {
        if (!std::isfinite(pt_up) || !std::isfinite(phi_up) || !std::isfinite(pt_down) || !std::isfinite(phi_down) ||
            pt_up < 0 || pt_down < 0)
            return met_p4;
        const LorentzVectorXYZ up(LorentzVectorM(pt_up, 0., phi_up, 0.));
        const LorentzVectorXYZ down(LorentzVectorM(pt_down, 0., phi_down, 0.));
        const double dx = sign * 0.5 * (up.px() - down.px());
        const double dy = sign * 0.5 * (up.py() - down.py());
        const double px = met_p4.px() + dx;
        const double py = met_p4.py() + dy;
        return LorentzVectorM(std::hypot(px, py), 0., std::atan2(py, px), 0.);
    }

}  // namespace correction