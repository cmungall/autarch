"""catalytic activity, acting on a tRNA."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.biochemical_context_utils import is_trna_like
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.aminoacyl_trna_ligase import AminoacylTRNALigase
from autarch.ontology.d_aminoacyl_trna_deacylase import DAminoacylTRNADeacylase
from autarch.ontology.trna_cytidine_5_methyltransferase import TRNACytidine5Methyltransferase
from autarch.ontology.trna_dihydrouridine_1617_synthase_nad_p import TRNADihydrouridine1617SynthaseNADP
from autarch.ontology.trna_dihydrouridine_20a20b_synthase_nad_p import TRNADihydrouridine20A20BSynthaseNADP


class CatalyticActivityActingOnATRNA(ExplicitGoAggregate):
    """catalytic activity, acting on a tRNA."""

    GO_ID = "GO:0140101"
    CONCEPT_PHRASE = "catalytic activity, acting on a tRNA"
    CHILD_CLASSES = (AminoacylTRNALigase, DAminoacylTRNADeacylase, TRNACytidine5Methyltransferase, TRNADihydrouridine1617SynthaseNADP, TRNADihydrouridine20A20BSynthaseNADP,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify explicit child matches or direct tRNA participant context."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result
        if any(is_trna_like(participant) for participant in reaction.all_participants()):
            return ClassificationResult(
                is_member=True,
                explanation="Catalytic activity acting on a tRNA: tRNA participant context",
            )
        return child_result
