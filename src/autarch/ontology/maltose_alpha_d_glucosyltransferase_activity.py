"""maltose alpha-D-glucosyltransferase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_D_MALTOSE = "CHEBI:140774"
CHEBI_ALPHA_ALPHA_TREHALOSE = "CHEBI:140775"


class MaltoseAlphaDGlucosyltransferaseActivity(ReactionClass):
    """maltose alpha-D-glucosyltransferase activity."""

    GO_ID = "GO:0047471"
    EC_NUMBER_PREFIX = "5.4.99.16"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_D_MALTOSE]
            and right_ids == [CHEBI_ALPHA_ALPHA_TREHALOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Maltose alpha-D-glucosyltransferase: maltose rearranged to alpha,alpha-trehalose",
            )
        if (
            left_ids == [CHEBI_ALPHA_ALPHA_TREHALOSE]
            and right_ids == [CHEBI_D_MALTOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Maltose alpha-D-glucosyltransferase: maltose rearranged to alpha,alpha-trehalose (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the maltose to alpha,alpha-trehalose pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
