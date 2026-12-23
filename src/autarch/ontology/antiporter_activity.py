"""antiporter activity."""

from __future__ import annotations

from collections.abc import Iterable

from autarch.datamodel import ClassificationResult, Reaction
from autarch.etl.label_parser import ParsedParticipant, parse_reaction_label
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.transport_utils import TRANSPORT_SPECTATOR_IDS, transported_pairs

NUCLEOSIDE_TRIPHOSPHATE_NAMES = {
    "atp",
    "ctp",
    "gtp",
    "utp",
    "nucleoside triphosphate",
}
NUCLEOSIDE_DIPHOSPHATE_NAMES = {
    "adp",
    "cdp",
    "gdp",
    "udp",
    "nucleoside diphosphate",
}
PHOSPHATE_PRODUCT_NAMES = {
    "diphosphate",
    "hydrogenphosphate",
    "orthophosphate",
    "phosphate",
    "phosphate(3-)",
    "pi",
    "pyrophosphate",
}
WATER_NAMES = {"h2o", "water"}
Direction = tuple[str, str]


def _normalized_label_name(name: str) -> str:
    """Normalize label names for matching molecules across a transport equation."""
    return " ".join(name.casefold().split())


def _participant_names(participants: Iterable[ParsedParticipant]) -> set[str]:
    """Return normalized participant names from parsed RHEA label participants."""
    return {_normalized_label_name(participant.name) for participant in participants}


def _has_nucleoside_triphosphate_hydrolysis_context(
    left_participants: Iterable[ParsedParticipant],
    right_participants: Iterable[ParsedParticipant],
) -> bool:
    """Return True when label context shows primary ATPase-like coupling."""
    left_names = _participant_names(left_participants)
    right_names = _participant_names(right_participants)
    return (
        bool(left_names & NUCLEOSIDE_TRIPHOSPHATE_NAMES)
        and bool(left_names & WATER_NAMES)
        and bool(right_names & NUCLEOSIDE_DIPHOSPHATE_NAMES)
        and bool(right_names & PHOSPHATE_PRODUCT_NAMES)
    )


def _has_opposed_directions(directions: set[Direction]) -> bool:
    """Return True when at least one transport direction is reversed by another."""
    return any((to_location, from_location) in directions for from_location, to_location in directions)


def _format_directions(directions: set[Direction]) -> str:
    """Render transport directions for classifier explanations."""
    return ", ".join(
        f"{from_location}->{to_location}" for from_location, to_location in sorted(directions)
    )


def _label_antiport_directions(label: str) -> set[Direction]:
    """Return opposed transport directions parsed from a RHEA reaction label."""
    if not label:
        return set()

    left_participants, right_participants = parse_reaction_label(label)
    if _has_nucleoside_triphosphate_hydrolysis_context(left_participants, right_participants):
        return set()

    right_locations_by_name: dict[str, set[str]] = {}
    for participant in right_participants:
        if participant.location is None:
            continue
        name = _normalized_label_name(participant.name)
        right_locations_by_name.setdefault(name, set()).add(participant.location)

    directions: set[Direction] = set()
    transported_names: set[str] = set()
    for participant in left_participants:
        if participant.location is None:
            continue
        name = _normalized_label_name(participant.name)
        for right_location in right_locations_by_name.get(name, set()):
            if participant.location == right_location:
                continue
            directions.add((participant.location, right_location))
            transported_names.add(name)

    if len(transported_names) < 2 or not _has_opposed_directions(directions):
        return set()

    return directions


def _label_antiport_result(label_directions: set[Direction]) -> ClassificationResult | None:
    """Return a positive result when label-parsed locations show antiport."""
    if not label_directions:
        return None
    direction_text = _format_directions(label_directions)
    return ClassificationResult(
        is_member=True,
        explanation=f"Antiporter activity: label locations show opposed transport ({direction_text})",
    )


class AntiporterActivity(ReactionClass):
    """antiporter activity."""

    GO_ID = "GO:0015297"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    COUPLING_SPECTATOR_IDS = TRANSPORT_SPECTATOR_IDS - {CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        label_directions = _label_antiport_directions(reaction.label)

        if not reaction.is_transport_reaction():
            label_result = _label_antiport_result(label_directions)
            if label_result is not None:
                return label_result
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
            label_result = _label_antiport_result(label_directions)
            if label_result is not None:
                return label_result
            return ClassificationResult(
                is_member=False,
                explanation="Antiport requires at least two transported substrates",
            )

        directions: set[Direction] = {
            (left_participant.location, right_participant.location)
            for left_participant, right_participant in transported
            if left_participant.location is not None and right_participant.location is not None
        }
        if not _has_opposed_directions(directions):
            label_result = _label_antiport_result(label_directions)
            if label_result is not None:
                return label_result
            return ClassificationResult(
                is_member=False,
                explanation="No oppositely directed transport detected",
            )

        direction_text = _format_directions(directions)
        return ClassificationResult(
            is_member=True,
            explanation=f"Antiporter activity: oppositely directed transport ({direction_text})",
        )
