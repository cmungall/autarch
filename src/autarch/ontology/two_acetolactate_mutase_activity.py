"""2-acetolactate mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_TWO_ACETOLACTATE = "CHEBI:57774"
CHEBI_THREE_HYDROXY_3_METHYL_2_OXOBUTANOATE = "CHEBI:11812"


class TwoAcetolactateMutaseActivity(ReactionClass):
    """2-acetolactate mutase activity."""

    GO_ID = "GO:0047534"
    EC_NUMBER_PREFIX = "5.4.99.3"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_TWO_ACETOLACTATE]
            and right_ids == [CHEBI_THREE_HYDROXY_3_METHYL_2_OXOBUTANOATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="2-Acetolactate mutase: 2-acetolactate rearranged to 3-hydroxy-3-methyl-2-oxobutanoate",
            )
        if (
            left_ids == [CHEBI_THREE_HYDROXY_3_METHYL_2_OXOBUTANOATE]
            and right_ids == [CHEBI_TWO_ACETOLACTATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="2-Acetolactate mutase: 2-acetolactate rearranged to 3-hydroxy-3-methyl-2-oxobutanoate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the 2-acetolactate to 3-hydroxy-3-methyl-2-oxobutanoate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
