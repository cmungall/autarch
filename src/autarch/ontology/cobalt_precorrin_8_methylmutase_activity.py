"""cobalt-precorrin-8 methylmutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_COBALT_PRECORRIN_8X = "CHEBI:70792"
CHEBI_COB_II_YRINATE = "CHEBI:58894"


class CobaltPrecorrin8MethylmutaseActivity(ReactionClass):
    """cobalt-precorrin-8 methylmutase activity."""

    GO_ID = "GO:0043778"
    EC_NUMBER_PREFIX = "5.4.99.60"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if left_ids == [CHEBI_COBALT_PRECORRIN_8X] and right_ids == [CHEBI_COB_II_YRINATE]:
            return ClassificationResult(
                is_member=True,
                explanation="Cobalt-precorrin-8 methylmutase: cobalt-precorrin-8X rearranged to cob(II)yrinate",
            )
        if left_ids == [CHEBI_COB_II_YRINATE] and right_ids == [CHEBI_COBALT_PRECORRIN_8X]:
            return ClassificationResult(
                is_member=True,
                explanation="Cobalt-precorrin-8 methylmutase: cobalt-precorrin-8X rearranged to cob(II)yrinate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the cobalt-precorrin-8X to cob(II)yrinate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
