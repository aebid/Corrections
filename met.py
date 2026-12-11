import copy
from .CorrectionsCore import *


class METCorrProducer:

    def __init__(self):
        declareProviderHeader("met.h")

    def getMET(self, df, source_dict, MET_type):
        MET_objs = {"Electron", "Muon", "Tau", "Jet"}
        # In the tree of a source, the objects it does not shift keep their Central
        # correction (applyScaleUncertainties), so its MET takes their Central deltas.
        central_objs = set(source_dict[central]).intersection(MET_objs)
        source_dict_upd = copy.deepcopy(source_dict)
        for source, all_source_objs in source_dict.items():
            source_objs = set(all_source_objs).intersection(MET_objs)
            if source == central or len(source_objs) > 0:
                updateSourceDict(source_dict_upd, source, "MET")
                for scale in getScales(source):
                    syst_name = getSystName(source, scale)
                    p4_delta_list = [
                        f"{obj}_p4_{syst_name}_delta" for obj in sorted(source_objs)
                    ] + [
                        f"{obj}_p4_{central}_delta"
                        for obj in sorted(central_objs - source_objs)
                    ]
                    p4_delta_str = ", ".join(p4_delta_list)

                    df = df.Define(
                        f"{MET_type}_p4_{syst_name}",
                        f"::correction::ShiftMet({MET_type}_p4_{nano}, {{ {p4_delta_str} }}, false)",
                    )
                    df = df.Define(
                        f"{MET_type}_p4_{syst_name}_delta",
                        f"{MET_type}_p4_{syst_name} - {MET_type}_p4_{nano}",
                    )

        return df, source_dict_upd

    # Unclustered-energy uncertainty of the MET (MC only): its own source, whose only shifted
    # object is the MET. The jets and leptons of its trees stay at Central.
    unclusteredSource = "UnclusteredEnergy"

    def getUnclusteredVariations(self, df, source_dict, MET_type):
        """Define {MET_type}_p4_UnclusteredEnergy{Up,Down}.

        The variation is the analysis MET of the Central tree plus the change NanoAOD gives for
        the unclustered energy, {MET_type}_{pt,phi}Unclustered{Up,Down} minus the NanoAOD MET,
        as nanoAOD-tools does for the Type-1 MET. Without object corrections the analysis MET is
        the NanoAOD MET.
        """
        columns = set(df.GetColumnNames())
        base = f"{MET_type}_p4_{central}"
        if base not in columns:
            base = f"{MET_type}_p4_{nano}"
        source = METCorrProducer.unclusteredSource
        updateSourceDict(source_dict, source, "MET")
        for scale in getScales(source):
            syst_name = getSystName(source, scale)
            pt = f"{MET_type}_ptUnclustered{scale}"
            phi = f"{MET_type}_phiUnclustered{scale}"
            missing = [c for c in (pt, phi) if c not in columns]
            if missing:
                raise RuntimeError(
                    f"The MET unclustered-energy uncertainty needs {missing} in the input."
                    " Disable the metUnclustered correction for this dataset otherwise."
                )
            df = df.Define(
                f"{MET_type}_p4_{syst_name}",
                f"::correction::ShiftMetUnclustered({base}, {MET_type}_p4_{nano}, {pt}, {phi})",
            )
            df = df.Define(
                f"{MET_type}_p4_{syst_name}_delta",
                f"{MET_type}_p4_{syst_name} - {MET_type}_p4_{nano}",
            )
        return df, source_dict
