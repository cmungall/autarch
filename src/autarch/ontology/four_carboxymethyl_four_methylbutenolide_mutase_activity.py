"""4-carboxymethyl-4-methylbutenolide mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_FOUR_METHYLMUCONOLACTONE = "CHEBI:57888"
CHEBI_THREE_METHYLMUCONOLACTONE = "CHEBI:57883"


class FourCarboxymethylFourMethylbutenolideMutaseActivity(ReactionClass):
    """4-carboxymethyl-4-methylbutenolide mutase activity."""

    GO_ID = "GO:0047469"
    EC_NUMBER_PREFIX = "5.4.99.14"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_FOUR_METHYLMUCONOLACTONE]
            and right_ids == [CHEBI_THREE_METHYLMUCONOLACTONE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="4-Carboxymethyl-4-methylbutenolide mutase: 4-methylmuconolactone rearranged to 3-methylmuconolactone",
            )
        if (
            left_ids == [CHEBI_THREE_METHYLMUCONOLACTONE]
            and right_ids == [CHEBI_FOUR_METHYLMUCONOLACTONE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="4-Carboxymethyl-4-methylbutenolide mutase: 4-methylmuconolactone rearranged to 3-methylmuconolactone (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the 4-methylmuconolactone to 3-methylmuconolactone pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
