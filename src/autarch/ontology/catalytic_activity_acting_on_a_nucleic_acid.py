"""catalytic activity, acting on a nucleic acid."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.biochemical_context_utils import is_nucleic_acid_like
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.aminoacyl_trna_ligase import AminoacylTRNALigase
from autarch.ontology.d_aminoacyl_trna_deacylase import DAminoacylTRNADeacylase
from autarch.ontology.helicase import Helicase
from autarch.ontology.rna_methyltransferase import RNAMethyltransferase
from autarch.ontology.rna_nuclease import RNANuclease
from autarch.ontology.rna_polymerase import RNAPolymerase
from autarch.ontology.rrna_small_subunit_pseudouridine_methyltransferase_nep1 import RRNASmallSubunitPseudouridineMethyltransferaseNep1
from autarch.ontology.trna_cytidine_5_methyltransferase import TRNACytidine5Methyltransferase
from autarch.ontology.trna_dihydrouridine_1617_synthase_nad_p import TRNADihydrouridine1617SynthaseNADP
from autarch.ontology.trna_dihydrouridine_20a20b_synthase_nad_p import TRNADihydrouridine20A20BSynthaseNADP


class CatalyticActivityActingOnANucleicAcid(ExplicitGoAggregate):
    """catalytic activity, acting on a nucleic acid."""

    GO_ID = "GO:0140640"
    CONCEPT_PHRASE = "catalytic activity, acting on a nucleic acid"
    CHILD_CLASSES = (AminoacylTRNALigase, DAminoacylTRNADeacylase, Helicase, RNAMethyltransferase, RNANuclease, RNAPolymerase, TRNACytidine5Methyltransferase, RRNASmallSubunitPseudouridineMethyltransferaseNep1, TRNADihydrouridine1617SynthaseNADP, TRNADihydrouridine20A20BSynthaseNADP,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify explicit child matches or direct nucleic-acid context."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result
        if any(
            is_nucleic_acid_like(participant)
            for participant in reaction.all_participants()
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Catalytic activity acting on a nucleic acid: RNA/DNA participant context",
            )
        return child_result
