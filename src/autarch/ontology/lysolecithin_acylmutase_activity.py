"""lysolecithin acylmutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_ONE_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE = "CHEBI:58168"
CHEBI_TWO_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE = "CHEBI:57875"


class LysolecithinAcylmutaseActivity(ReactionClass):
    """lysolecithin acylmutase activity."""

    GO_ID = "GO:0050070"
    EC_NUMBER_PREFIX = "5.4.1.1"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_ONE_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE]
            and right_ids == [CHEBI_TWO_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Lysolecithin acylmutase: 1-acyl phosphocholine rearranged to 2-acyl phosphocholine",
            )
        if (
            left_ids == [CHEBI_TWO_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE]
            and right_ids == [CHEBI_ONE_ACYL_SN_GLYCERO_3_PHOSPHOCHOLINE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Lysolecithin acylmutase: 1-acyl phosphocholine rearranged to 2-acyl phosphocholine (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the 1-acyl to 2-acyl phosphocholine pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
