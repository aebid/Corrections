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

        The variation is the analysis MET of the Central tree shifted by +-(Up - Down) / 2 of the
        NanoAOD MET with the unclustered energy shifted, {MET_type}_{pt,phi}Unclustered{Up,Down}
        (ShiftMetUnclustered in met.h: the half difference cancels the same-side Type-1 offset of
        the PuppiMET variations; events with non-finite inputs keep the Central MET). Without
        object corrections the analysis MET is the NanoAOD MET.
        """
        columns = {str(c) for c in df.GetColumnNames()}
        inputs = {
            scale: (
                f"{MET_type}_ptUnclustered{scale}",
                f"{MET_type}_phiUnclustered{scale}",
            )
            for scale in [up, down]
        }
        missing = [c for pair in inputs.values() for c in pair if c not in columns]
        if missing:
            raise RuntimeError(
                f"The MET unclustered-energy uncertainty (metUnclustered) needs the {MET_type}"
                f" branches {missing}, which are not in the input."
            )
        base = f"{MET_type}_p4_{central}"
        if base not in columns:
            base = f"{MET_type}_p4_{nano}"
        source = METCorrProducer.unclusteredSource
        source_dict_upd = copy.deepcopy(source_dict)
        updateSourceDict(source_dict_upd, source, "MET")
        args = ", ".join([*inputs[up], *inputs[down]])
        for scale in getScales(source):
            syst_name = getSystName(source, scale)
            sign = 1 if scale == up else -1
            df = df.Define(
                f"{MET_type}_p4_{syst_name}",
                f"::correction::ShiftMetUnclustered({base}, {args}, {sign})",
            )
            df = df.Define(
                f"{MET_type}_p4_{syst_name}_delta",
                f"{MET_type}_p4_{syst_name} - {MET_type}_p4_{nano}",
            )
        return df, source_dict_upd
