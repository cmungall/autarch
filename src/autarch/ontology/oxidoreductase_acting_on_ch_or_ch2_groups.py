"""Oxidoreductase acting on CH or CH2 groups reaction classification.

EC 1.17: Oxidoreductases acting on CH or CH2 groups.
These enzymes oxidize C-H bonds in contexts that are NOT alcohol (C-OH),
amine (C-NH2/C-NH), or aldehyde (C=O) groups. Examples include xanthine
oxidase, ribonucleoside-diphosphate reductase, and 4-hydroxyphenylpyruvate
dioxygenase.

Key features:
- Disulfide/thioredoxin acceptors (ribonucleoside-diphosphate reductase)
- O2 acceptors with specialized substrates (xanthine oxidase)
- Oxidation at sp3 carbon in non-standard contexts
"""

import re

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.oxidoreductase_acting_on_ch_or_ch2_groups_disulfide_as_acceptor import (
    OxidoreductaseActingOnCHOrCH2GroupsDisulfideAsAcceptor,
)

XANTHINE_LABEL = re.compile(r"\bxanthine\b")
OXIDIZED_IRON_SULFUR_CHEBIS = {"CHEBI:33737", "CHEBI:33722"}
REDUCED_IRON_SULFUR_CHEBIS = {"CHEBI:33738", "CHEBI:33723"}
CH_CH2_LABEL_FAMILIES = (
    ("catechin", "leucocyanidin"),
    ("nicotinate", "hydroxynicotinate"),
    ("hydroxynicotinate", "dihydroxynicotinate"),
    ("juglone", "naphthoquinone"),
    ("methylphenol", "hydroxybenzaldehyde"),
    ("4-hydroxyphenylpyruvate",),
    ("ribonucleoside-diphosphate reductase",),
    ("ribonucleoside diphosphate reductase",),
)
CARRIER_CH_CH2_LABEL_FAMILIES = (
    ("methylphenol", "hydroxybenzaldehyde"),
    ("isopentenyl diphosphate", "hydroxy-3-methylbut-2-enyl diphosphate"),
    ("dimethylallyl diphosphate", "hydroxy-3-methylbut-2-enyl diphosphate"),
    (
        "hydroxy-3-methylbut-2-enyl diphosphate",
        "2-c-methyl-d-erythritol 2,4-cyclic diphosphate",
    ),
)


class OxidoreductaseActingOnCHOrCH2Groups(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which a CH or CH2 group acts as hydrogen or electron donor and reduces an acceptor."""

    GO_ID = "GO:0016725"  # oxidoreductase activity, acting on CH or CH2 groups
    EC_NUMBER_PREFIX = "1.17.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on CH or CH2 groups.

        Strategy:
        1. Must be an oxidoreductase (parent class check)
        2. Look for thioredoxin/disulfide acceptors (EC 1.17.4 - reductases)
        3. Look for label indicators: xanthine, ribonucleoside-diphosphate reductase
        """
        disulfide_acceptor_result = (
            OxidoreductaseActingOnCHOrCH2GroupsDisulfideAsAcceptor().check_membership(
                reaction
            )
        )
        if disulfide_acceptor_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH/CH2 oxidoreductase parent via disulfide-acceptor child: "
                    f"{disulfide_acceptor_result.explanation}"
                ),
            )

        label_lower = reaction.label.lower() if reaction.label else ""
        has_ch_label = _has_supported_ch_ch2_label(label_lower)

        if _has_supported_carrier_ch_ch2_label(
            label_lower
        ) and _has_oxidized_to_reduced_carrier(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH/CH2 oxidoreductase: supported substrate-family label "
                    "with oxidized-to-reduced ferredoxin/azurin carrier"
                ),
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        if has_ch_label:
            return ClassificationResult(
                is_member=True,
                explanation=f"CH/CH2 oxidoreductase: label match in '{label_lower}'",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No CH/CH2 oxidoreductase pattern detected",
        )


def _has_supported_ch_ch2_label(label_lower: str) -> bool:
    """Return True when the label names a supported EC 1.17 substrate family."""
    if XANTHINE_LABEL.search(label_lower) and "urate" in label_lower:
        return True
    return any(
        all(_label_has_term(label_lower, term) for term in family)
        for family in CH_CH2_LABEL_FAMILIES
    )


def _has_supported_carrier_ch_ch2_label(label_lower: str) -> bool:
    """Return True for EC 1.17 labels that need a non-generic protein carrier."""
    return any(
        all(_label_has_term(label_lower, term) for term in family)
        for family in CARRIER_CH_CH2_LABEL_FAMILIES
    )


def _label_has_term(label_lower: str, term: str) -> bool:
    """Match a chemical label term without matching it inside longer names."""
    return (
        re.search(rf"(?<![a-z0-9]){re.escape(term)}(?![a-z0-9])", label_lower)
        is not None
    )


def _has_oxidized_to_reduced_carrier(reaction: Reaction) -> bool:
    """Return True for explicit oxidized-to-reduced ferredoxin/azurin carriers."""
    return (
        _has_oxidized_carrier(reaction.left_participants)
        and _has_reduced_carrier(reaction.right_participants)
    ) or _label_has_oxidized_to_reduced_carrier(reaction.label)


def _label_has_oxidized_to_reduced_carrier(label: str | None) -> bool:
    """Return True when the label has oxidized carrier on the left and reduced on the right."""
    if not label or "=" not in label:
        return False
    left_label, right_label = label.lower().split("=", maxsplit=1)
    return _text_has_stateful_carrier(
        left_label, "oxidized"
    ) and _text_has_stateful_carrier(right_label, "reduced")


def _text_has_stateful_carrier(text: str, state: str) -> bool:
    return state in text and (
        "ferredoxin" in text or "azurin" in text or "[4fe-4s]" in text
    )


def _has_oxidized_carrier(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id in OXIDIZED_IRON_SULFUR_CHEBIS
        or _name_has_stateful_carrier(participant, "oxidized")
        for participant in participants
    )


def _has_reduced_carrier(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id in REDUCED_IRON_SULFUR_CHEBIS
        or _name_has_stateful_carrier(participant, "reduced")
        for participant in participants
    )


def _name_has_stateful_carrier(participant: Participant, state: str) -> bool:
    name = (participant.name or "").lower()
    return _text_has_stateful_carrier(name, state)
