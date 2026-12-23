"""S-adenosylmethionine-dependent methyltransferase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.five_methyltetrahydropteroyltriglutamate_homocysteine_s_methyltransferase import (
    FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.methionine_s_methyltransferase import MethionineSMethyltransferase
from autarch.ontology.methyltransferase import Methyltransferase
from autarch.ontology.n_methyltransferase import NMethyltransferase
from autarch.ontology.o_methyltransferase import OMethyltransferase
from autarch.ontology.rrna_small_subunit_pseudouridine_methyltransferase_nep1 import (
    RRNASmallSubunitPseudouridineMethyltransferaseNep1,
)
from autarch.ontology.trna_cytidine_5_methyltransferase import (
    TRNACytidine5Methyltransferase,
)


class SAdenosylmethionineDependentMethyltransferase(ExplicitGoAggregate):
    """S-adenosylmethionine-dependent methyltransferase activity."""

    GO_ID = "GO:0008757"
    CONCEPT_PHRASE = "S-adenosylmethionine-dependent methyltransferase activity"
    CHILD_CLASSES = (
        Methyltransferase,
        NMethyltransferase,
        OMethyltransferase,
        TRNACytidine5Methyltransferase,
        RRNASmallSubunitPseudouridineMethyltransferaseNep1,
        MethionineSMethyltransferase,
        FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Require SAM/SAH coupling before delegating to methyltransferase rules."""
        if not _has_sam_sah_pair(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Requires SAM and SAH on opposite sides for S-adenosylmethionine-dependent methyltransferase activity",
            )

        return super().check_membership_impl(reaction)


def _has_sam_sah_pair(reaction: Reaction) -> bool:
    """Return True when SAM and SAH appear on opposite sides of the reaction."""
    return (
        _has_sam(reaction.left_participants) and _has_sah(reaction.right_participants)
    ) or (
        _has_sam(reaction.right_participants) and _has_sah(reaction.left_participants)
    )


def _has_sam(participants: list[Participant]) -> bool:
    """Return True when SAM appears by identifier or name."""
    return any(
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in (participant.name or "").casefold()
        for participant in participants
    )


def _has_sah(participants: list[Participant]) -> bool:
    """Return True when SAH appears by identifier or name."""
    return any(
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in (participant.name or "").casefold()
        for participant in participants
    )
