"""symporter activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.transport_utils import (
    TRANSPORT_SPECTATOR_IDS,
    format_transport_directions,
    label_transport_directions_by_name,
    transported_pairs,
    transport_identity,
)


class SymporterActivity(ReactionClass):
    """symporter activity."""

    GO_ID = "GO:0015293"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    COUPLING_SPECTATOR_IDS = TRANSPORT_SPECTATOR_IDS - {CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate between locations",
            )

        transported = [
            (left_participant, right_participant)
            for left_participant, right_participant in transported_pairs(reaction)
            if left_participant.chebi_id not in self.COUPLING_SPECTATOR_IDS
        ]
        if len(transported) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="Symport requires at least two transported substrates",
            )
        if (
            len(
                {
                    transport_identity(left_participant)
                    for left_participant, _ in transported
                }
            )
            < 2
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Symport requires distinct transported substrates",
            )

        label_directions_by_name = label_transport_directions_by_name(reaction.label)
        label_directions = {
            direction
            for directions in label_directions_by_name.values()
            for direction in directions
        }
        if len(label_directions_by_name) >= 2:
            if len(label_directions) != 1:
                return ClassificationResult(
                    is_member=False,
                    explanation=(
                        "Label transport directions are not aligned "
                        f"({format_transport_directions(label_directions)})"
                    ),
                )

            direction = next(iter(label_directions))
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Symporter activity: label locations show coupled transport "
                    f"in one direction {direction[0]}->{direction[1]}"
                ),
            )

        directions = {
            (left_participant.location, right_participant.location)
            for left_participant, right_participant in transported
        }
        if len(directions) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Transport directions are not aligned",
            )

        structured_direction = next(iter(directions))
        return ClassificationResult(
            is_member=True,
            explanation=(
                "Symporter activity: coupled transport in one direction "
                f"{structured_direction[0]}->{structured_direction[1]}"
            ),
        )
