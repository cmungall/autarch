"""isomaltulose synthase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_SUCROSE = "CHEBI:17992"
CHEBI_ISOMALTULOSE = "CHEBI:18394"


class IsomaltuloseSynthaseActivity(ReactionClass):
    """isomaltulose synthase activity."""

    GO_ID = "GO:0050006"
    EC_NUMBER_PREFIX = "5.4.99.11"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if left_ids == [CHEBI_SUCROSE] and right_ids == [CHEBI_ISOMALTULOSE]:
            return ClassificationResult(
                is_member=True,
                explanation="Isomaltulose synthase: sucrose rearranged to 6-O-alpha-D-glucopyranosyl-D-fructose",
            )
        if left_ids == [CHEBI_ISOMALTULOSE] and right_ids == [CHEBI_SUCROSE]:
            return ClassificationResult(
                is_member=True,
                explanation="Isomaltulose synthase: sucrose rearranged to 6-O-alpha-D-glucopyranosyl-D-fructose (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the sucrose to isomaltulose pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
