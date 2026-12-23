"""9,12-octadecadienoate 8-hydroperoxide 8S-isomerase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_EIGHT_HYDROPEROXY_OCTADECADIENOATE = "CHEBI:58659"
CHEBI_SEVEN_EIGHT_DIHYDROXY_OCTADECADIENOATE = "CHEBI:57468"


class Octadecadienoate8HydroperoxideIsomeraseActivity(ReactionClass):
    """9,12-octadecadienoate 8-hydroperoxide 8S-isomerase activity."""

    GO_ID = "GO:0052879"
    EC_NUMBER_PREFIX = "5.4.4.6"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_EIGHT_HYDROPEROXY_OCTADECADIENOATE]
            and right_ids == [CHEBI_SEVEN_EIGHT_DIHYDROXY_OCTADECADIENOATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Octadecadienoate hydroperoxide isomerase: hydroperoxide rearranged to vicinal diol",
            )
        if (
            left_ids == [CHEBI_SEVEN_EIGHT_DIHYDROXY_OCTADECADIENOATE]
            and right_ids == [CHEBI_EIGHT_HYDROPEROXY_OCTADECADIENOATE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Octadecadienoate hydroperoxide isomerase: hydroperoxide rearranged to vicinal diol (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the octadecadienoate hydroperoxide to dihydroxy pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
