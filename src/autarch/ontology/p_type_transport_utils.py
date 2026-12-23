"""Shared P-type ATPase transport checks."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.atpase_coupled_monoatomic_cation_transmembrane_transporter_activity import (
    ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity,
)
from autarch.ontology.transport_utils import (
    Direction,
    coupled_transported_pairs,
    label_transport_directions_by_name,
)

CHEBI_CALCIUM = "CHEBI:29108"
CHEBI_CADMIUM = "CHEBI:48775"
CHEBI_COBALT = "CHEBI:48828"
CHEBI_COPPER_I = "CHEBI:49552"
CHEBI_COPPER_II = "CHEBI:29036"
CHEBI_H_PLUS = "CHEBI:15378"
CHEBI_MAGNESIUM = "CHEBI:18420"
CHEBI_MAGNESIUM_ALT = "CHEBI:29104"
CHEBI_MANGANESE = "CHEBI:29035"
CHEBI_POTASSIUM = "CHEBI:29103"
CHEBI_SILVER = "CHEBI:49468"
CHEBI_SODIUM = "CHEBI:29101"
CHEBI_ZINC = "CHEBI:29105"

PTYPE_CATION_DIRECTIONS: dict[str, set[Direction]] = {
    CHEBI_CALCIUM: {("in", "out")},
    CHEBI_CADMIUM: {("in", "out")},
    CHEBI_COBALT: {("out", "in")},
    CHEBI_COPPER_I: {("in", "out")},
    CHEBI_COPPER_II: {("in", "out")},
    CHEBI_H_PLUS: {("in", "out")},
    CHEBI_MAGNESIUM: {("out", "in")},
    CHEBI_MAGNESIUM_ALT: {("out", "in")},
    CHEBI_MANGANESE: {("in", "out")},
    CHEBI_POTASSIUM: {("out", "in")},
    CHEBI_SILVER: {("in", "out")},
    CHEBI_SODIUM: {("in", "out")},
    CHEBI_ZINC: {("in", "out")},
}

PTYPE_LABEL_NAMES_TO_CHEBI = {
    "ag(+)": CHEBI_SILVER,
    "ca(2+)": CHEBI_CALCIUM,
    "cd(2+)": CHEBI_CADMIUM,
    "co(2+)": CHEBI_COBALT,
    "cu(+)": CHEBI_COPPER_I,
    "cu(2+)": CHEBI_COPPER_II,
    "h(+)": CHEBI_H_PLUS,
    "k(+)": CHEBI_POTASSIUM,
    "mg(2+)": CHEBI_MAGNESIUM,
    "mn(2+)": CHEBI_MANGANESE,
    "na(+)": CHEBI_SODIUM,
    "zn(2+)": CHEBI_ZINC,
}


def check_p_type_cation_transport(
    reaction: Reaction,
    concept_phrase: str,
) -> ClassificationResult:
    """Return P-type wrapper membership from ATPase cation transport context."""
    child_result = ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity().check_membership(
        reaction
    )
    if not child_result.is_member:
        return ClassificationResult(
            is_member=False,
            explanation=f"{concept_phrase}: {child_result.explanation}",
        )

    transported = coupled_transported_pairs(reaction)
    if not transported:
        return ClassificationResult(
            is_member=False,
            explanation="ATPase-coupled cation transport but no transported ion pair",
        )

    label_directions = _ptype_label_directions_by_chebi(reaction)
    unsupported = []
    for left_participant, right_participant in transported:
        chebi_id = left_participant.chebi_id or ""
        allowed_directions = PTYPE_CATION_DIRECTIONS.get(chebi_id, set())
        observed_directions = label_directions.get(chebi_id)
        if observed_directions is None:
            if left_participant.location is None or right_participant.location is None:
                unsupported.append(left_participant)
                continue
            observed_directions = {
                (left_participant.location, right_participant.location)
            }
        if not observed_directions <= allowed_directions:
            unsupported.append(left_participant)
    if unsupported:
        names = ", ".join(
            participant.chebi_id or participant.name or "unknown"
            for participant in unsupported[:4]
        )
        return ClassificationResult(
            is_member=False,
            explanation=(
                "ATPase-coupled cation transport lacks a P-type ion/direction "
                f"context: {names}"
            ),
        )

    return ClassificationResult(
        is_member=True,
        explanation=f"{concept_phrase}: ATPase-coupled transport matches P-type ion/direction context",
    )


def _ptype_label_directions_by_chebi(reaction: Reaction) -> dict[str, set[Direction]]:
    """Return label-derived transport directions keyed by supported ion ChEBI."""
    directions_by_chebi: dict[str, set[Direction]] = {}
    for name, directions in label_transport_directions_by_name(reaction.label).items():
        chebi_id = PTYPE_LABEL_NAMES_TO_CHEBI.get(name)
        if chebi_id is None:
            continue
        directions_by_chebi.setdefault(chebi_id, set()).update(directions)
    return directions_by_chebi
