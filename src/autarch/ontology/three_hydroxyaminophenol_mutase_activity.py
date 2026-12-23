"""3-(hydroxyamino)phenol mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_THREE_HYDROXYAMINOPHENOL = "CHEBI:50446"
CHEBI_AMINOHYDROQUINONE = "CHEBI:13769"


class ThreeHydroxyaminophenolMutaseActivity(ReactionClass):
    """3-(hydroxyamino)phenol mutase activity."""

    GO_ID = "GO:0034022"
    EC_NUMBER_PREFIX = "5.4.4.3"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_THREE_HYDROXYAMINOPHENOL]
            and right_ids == [CHEBI_AMINOHYDROQUINONE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="3-(Hydroxyamino)phenol mutase: 3-(hydroxyamino)phenol rearranged to aminohydroquinone",
            )
        if (
            left_ids == [CHEBI_AMINOHYDROQUINONE]
            and right_ids == [CHEBI_THREE_HYDROXYAMINOPHENOL]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="3-(Hydroxyamino)phenol mutase: 3-(hydroxyamino)phenol rearranged to aminohydroquinone (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the 3-(hydroxyamino)phenol to aminohydroquinone pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
