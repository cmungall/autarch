"""methylaspartate mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_THREO_3_METHYL_L_ASPARTATE = "CHEBI:58724"
CHEBI_L_GLUTAMATE = "CHEBI:29985"


class MethylaspartateMutaseActivity(ReactionClass):
    """methylaspartate mutase activity."""

    GO_ID = "GO:0050097"
    EC_NUMBER_PREFIX = "5.4.99.1"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_THREO_3_METHYL_L_ASPARTATE]
            and right_ids == [CHEBI_L_GLUTAMATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Methylaspartate mutase: threo-3-methyl-L-aspartate rearranged to L-glutamate",
            )
        if (
            left_ids == [CHEBI_L_GLUTAMATE]
            and right_ids == [CHEBI_THREO_3_METHYL_L_ASPARTATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Methylaspartate mutase: threo-3-methyl-L-aspartate rearranged to L-glutamate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the threo-3-methyl-L-aspartate to L-glutamate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
