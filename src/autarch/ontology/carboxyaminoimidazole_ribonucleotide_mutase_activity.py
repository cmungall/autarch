"""5-(carboxyamino)imidazole ribonucleotide mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_CAIR = "CHEBI:58730"
CHEBI_AIR_CARBOXYLATE = "CHEBI:77657"


class CarboxyaminoimidazoleRibonucleotideMutaseActivity(ReactionClass):
    """5-(carboxyamino)imidazole ribonucleotide mutase activity."""

    GO_ID = "GO:0034023"
    EC_NUMBER_PREFIX = "5.4.99.18"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if left_ids == [CHEBI_CAIR] and right_ids == [CHEBI_AIR_CARBOXYLATE]:
            return ClassificationResult(
                is_member=True,
                explanation="Carboxyaminoimidazole ribonucleotide mutase: CAIR rearranged to AIR carboxylate",
            )
        if left_ids == [CHEBI_AIR_CARBOXYLATE] and right_ids == [CHEBI_CAIR]:
            return ClassificationResult(
                is_member=True,
                explanation="Carboxyaminoimidazole ribonucleotide mutase: CAIR rearranged to AIR carboxylate (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the CAIR to AIR carboxylate pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
