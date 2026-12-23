"""2-methyleneglutarate mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_TWO_METHYLENEGLUTARATE = "CHEBI:58056"
CHEBI_TWO_METHYLENE_3_METHYLSUCCINATE = "CHEBI:57637"


class TwoMethyleneglutarateMutaseActivity(ReactionClass):
    """2-methyleneglutarate mutase activity."""

    GO_ID = "GO:0047548"
    EC_NUMBER_PREFIX = "5.4.99.4"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_TWO_METHYLENEGLUTARATE]
            and right_ids == [CHEBI_TWO_METHYLENE_3_METHYLSUCCINATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="2-Methyleneglutarate mutase: 2-methyleneglutarate rearranged to 2-methylene-3-methylsuccinate",
            )
        if (
            left_ids == [CHEBI_TWO_METHYLENE_3_METHYLSUCCINATE]
            and right_ids == [CHEBI_TWO_METHYLENEGLUTARATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="2-Methyleneglutarate mutase: 2-methyleneglutarate rearranged to 2-methylene-3-methylsuccinate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the 2-methyleneglutarate to 2-methylene-3-methylsuccinate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
