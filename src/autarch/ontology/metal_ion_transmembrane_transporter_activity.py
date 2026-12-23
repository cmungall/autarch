"""metal ion transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.transport_utils import (
    TRANSPORT_SPECTATOR_IDS,
    coupled_transported_pairs,
    is_metal_ion,
)


class MetalIonTransmembraneTransporterActivity(ReactionClass):
    """metal ion transmembrane transporter activity."""

    GO_ID = "GO:0046873"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate between locations",
            )

        transported = coupled_transported_pairs(reaction)
        if not transported:
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate beyond coupling spectators",
            )

        if not any(is_metal_ion(left_participant) for left_participant, _ in transported):
            return ClassificationResult(
                is_member=False,
                explanation="No transported metal ion detected",
            )

        if not _has_only_transported_or_coupling_participants(reaction, transported):
            return ClassificationResult(
                is_member=False,
                explanation="Additional chemical transformation detected beyond metal ion transport",
            )
        return ClassificationResult(
            is_member=True,
            explanation="Metal ion transmembrane transporter activity",
        )


def _has_only_transported_or_coupling_participants(
    reaction: Reaction, transported: list[tuple[Participant, Participant]]
) -> bool:
    """Return True when every substantive participant is transported unchanged."""
    transported_left = {id(left_participant) for left_participant, _ in transported}
    transported_right = {id(right_participant) for _, right_participant in transported}
    return not (
        _has_untransported_reactive_participant(
            reaction.left_participants, transported_left
        )
        or _has_untransported_reactive_participant(
            reaction.right_participants, transported_right
        )
    )


def _has_untransported_reactive_participant(
    participants: list[Participant], transported_ids: set[int]
) -> bool:
    for participant in participants:
        if participant.chebi_id in TRANSPORT_SPECTATOR_IDS:
            continue
        if id(participant) not in transported_ids:
            return True
    return False
