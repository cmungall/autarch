"""chorismate mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_CHORISMATE = "CHEBI:29748"
CHEBI_PREPHENATE = "CHEBI:29934"


class ChorismateMutaseActivity(ReactionClass):
    """chorismate mutase activity."""

    GO_ID = "GO:0004106"
    EC_NUMBER_PREFIX = "5.4.99.5"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if left_ids == [CHEBI_CHORISMATE] and right_ids == [CHEBI_PREPHENATE]:
            return ClassificationResult(
                is_member=True,
                explanation="Chorismate mutase activity: chorismate rearranged to prephenate",
            )
        if left_ids == [CHEBI_PREPHENATE] and right_ids == [CHEBI_CHORISMATE]:
            return ClassificationResult(
                is_member=True,
                explanation="Chorismate mutase activity: chorismate rearranged to prephenate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the chorismate to prephenate rearrangement pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
