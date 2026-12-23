"""(hydroxyamino)benzene mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_N_PHENYLHYDROXYLAMINE = "CHEBI:28902"
CHEBI_TWO_AMINOPHENOL = "CHEBI:18112"


class HydroxyaminobenzeneMutaseActivity(ReactionClass):
    """(hydroxyamino)benzene mutase activity."""

    GO_ID = "GO:0018824"
    EC_NUMBER_PREFIX = "5.4.4.1"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_N_PHENYLHYDROXYLAMINE]
            and right_ids == [CHEBI_TWO_AMINOPHENOL]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="(Hydroxyamino)benzene mutase: N-phenylhydroxylamine rearranged to 2-aminophenol",
            )
        if (
            left_ids == [CHEBI_TWO_AMINOPHENOL]
            and right_ids == [CHEBI_N_PHENYLHYDROXYLAMINE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="(Hydroxyamino)benzene mutase: N-phenylhydroxylamine rearranged to 2-aminophenol (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the N-phenylhydroxylamine to 2-aminophenol pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
