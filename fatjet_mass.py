from .CorrectionsCore import *


class FatJetMassProducer:
    """AK8 jet mass scale (JMS) and resolution (JMR) variations, MC only.

    JMAR recommendation for DNN-regressed masses: no central correction, uncertainties of 2%
    (JMS) and 3% (JMR); see fatjet_mass.h for the references and the method. Each source
    shifts only the mass of FatJet_p4, starting from the Central correction (JEC + JER) when
    it is there. Every other object keeps its Central p4 in these trees, and so does MET,
    which does not take FatJet deltas.

    JMS: m x (1 +- jms).
    JMR: up = m x (1 + jmr x N(0, 1)), the Gaussian number fixed by (run, lumi, event, jet
    index); down = nominal (negative smearing has no meaning).

    Configuration (corrections.fatjet_mass): jms, jmr (relative, defaults 0.02 and 0.03) and
    the source names (jms_source, jmr_source, defaults JMS and JMR).
    """

    def __init__(self, config=None):
        config = config or {}
        self.jms = float(config.get("jms", 0.02))
        self.jmr = float(config.get("jmr", 0.03))
        self.jms_source = config.get("jms_source", "JMS")
        self.jmr_source = config.get("jmr_source", "JMR")
        if self.jms <= 0 or self.jmr <= 0:
            raise RuntimeError(
                f"fatjet_mass: jms and jmr must be positive, got {self.jms}, {self.jmr}"
            )
        declareProviderHeader("fatjet_mass.h")

    def getP4Variations(self, df, source_dict):
        columns = set(df.GetColumnNames())
        base = (
            f"FatJet_p4_{central}"
            if f"FatJet_p4_{central}" in columns
            else "FatJet_p4_nano"
        )
        ns = "::correction::fatjet_mass"
        shifted = {
            (self.jms_source, up): f"{ns}::scaleMass({base}, {1 + self.jms!r})",
            (self.jms_source, down): f"{ns}::scaleMass({base}, {1 - self.jms!r})",
            (self.jmr_source, up): (
                f"{ns}::smearMass({base}, {self.jmr!r}, run, luminosityBlock, event)"
            ),
            (self.jmr_source, down): base,
        }
        for source in [self.jms_source, self.jmr_source]:
            updateSourceDict(source_dict, source, "FatJet")
            for scale in getScales(source):
                syst_name = getSystName(source, scale)
                df = df.Define(f"FatJet_p4_{syst_name}", shifted[(source, scale)])
                df = df.Define(
                    f"FatJet_p4_{syst_name}_delta",
                    f"FatJet_p4_{syst_name} - FatJet_p4_{nano}",
                )
        return df, source_dict
