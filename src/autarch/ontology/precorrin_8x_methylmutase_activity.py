"""precorrin-8X methylmutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_PRECORRIN_8X = "CHEBI:58581"
CHEBI_HYDROGENOBYRINATE = "CHEBI:77873"


class Precorrin8XMethylmutaseActivity(ReactionClass):
    """precorrin-8X methylmutase activity."""

    GO_ID = "GO:0016993"
    EC_NUMBER_PREFIX = "5.4.99.61"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if left_ids == [CHEBI_PRECORRIN_8X] and right_ids == [CHEBI_HYDROGENOBYRINATE]:
            return ClassificationResult(
                is_member=True,
                explanation="Precorrin-8X methylmutase: precorrin-8X rearranged to hydrogenobyrinate",
            )
        if left_ids == [CHEBI_HYDROGENOBYRINATE] and right_ids == [CHEBI_PRECORRIN_8X]:
            return ClassificationResult(
                is_member=True,
                explanation="Precorrin-8X methylmutase: precorrin-8X rearranged to hydrogenobyrinate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the precorrin-8X to hydrogenobyrinate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
