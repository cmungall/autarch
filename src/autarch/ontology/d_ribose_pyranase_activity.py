"""D-ribose pyranase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_BETA_D_RIBOPYRANOSE = "CHEBI:27476"
CHEBI_BETA_D_RIBOFURANOSE = "CHEBI:47002"
CHEBI_BETA_D_ALLOFURANOSE = "CHEBI:50256"
CHEBI_BETA_D_ALLOPYRANOSE = "CHEBI:40656"

SUPPORTED_PAIRS = (
    (CHEBI_BETA_D_RIBOPYRANOSE, CHEBI_BETA_D_RIBOFURANOSE, "beta-D-ribose"),
    (CHEBI_BETA_D_ALLOFURANOSE, CHEBI_BETA_D_ALLOPYRANOSE, "beta-D-allose"),
)


class DRibosePyranaseActivity(ReactionClass):
    """D-ribose pyranase activity."""

    GO_ID = "GO:0062193"
    EC_NUMBER_PREFIX = "5.4.99.62"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        for pyranose, furanose, label in SUPPORTED_PAIRS:
            if left_ids == [pyranose] and right_ids == [furanose]:
                return ClassificationResult(
                    is_member=True,
                    explanation=f"D-ribose pyranase: {label} pyranose-furanose rearrangement",
                )
            if left_ids == [furanose] and right_ids == [pyranose]:
                return ClassificationResult(
                    is_member=True,
                    explanation=f"D-ribose pyranase: {label} pyranose-furanose rearrangement (reverse reaction orientation)",
                )

        return ClassificationResult(
            is_member=False,
            explanation="Requires a supported beta-D-ribose or beta-D-allose pyranose-furanose pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
