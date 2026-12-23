"""Simplified Ligase reaction classification.

Ligases form bonds using ATP energy.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.reaction import ReactionClass

from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CMP,
    CHEBI_CTP,
    CHEBI_CO2,
    CHEBI_DIPHOSPHATE,
    CHEBI_FADH2,
    CHEBI_GDP,
    CHEBI_GMP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UMP,
    CHEBI_UTP,
)

CHEBI_POLYPHOSPHATE = "CHEBI:16838"
CHEBI_BICARBONATE = "CHEBI:17544"

NTP_REACTANTS = {CHEBI_ATP, CHEBI_GTP, CHEBI_UTP, CHEBI_CTP}
SPENT_NUCLEOTIDES = {
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_GDP,
    CHEBI_GMP,
    CHEBI_UDP,
    CHEBI_UMP,
    CHEBI_CDP,
    CHEBI_CMP,
}
FREE_PHOSPHATE_PRODUCTS = {CHEBI_PHOSPHATE, CHEBI_DIPHOSPHATE, CHEBI_POLYPHOSPHATE}
REDOX_OR_OXYGEN_CHEBIS = {
    CHEBI_O2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_FADH2,
}
ENERGY_PRODUCT_BY_NTP = {
    CHEBI_ATP: {CHEBI_ADP, CHEBI_AMP},
    CHEBI_GTP: {CHEBI_GDP, CHEBI_GMP},
    CHEBI_UTP: {CHEBI_UDP, CHEBI_UMP},
    CHEBI_CTP: {CHEBI_CDP, CHEBI_CMP},
}
ENERGY_PRODUCT_NAMES_BY_NTP_NAME = {
    "atp": {"adp", "amp"},
    "gtp": {"gdp", "gmp"},
    "utp": {"udp", "ump"},
    "ctp": {"cdp", "cmp"},
}


class Ligase(ReactionClass):
    """ligase"""

    GO_ID = "GO:0016874"  # ligase activity
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "6.-.-.-"  # All ligases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a ligase.

        Simple criteria:
        - NTP consumption to a spent nucleotide
        - Free phosphate or diphosphate release
        - Multiple substrates combining (bond formation)
        - Not simple hydrolysis, transport, or redox-coupled chemistry
        """
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not ligase chemistry",
            )

        if _has_redox_or_oxygen_participant(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="External redox or oxygen chemistry - not ligase chemistry",
            )

        if type(self) is Ligase:
            child_result = _supported_child_ligase_result(reaction)
            if child_result.is_member:
                return child_result

        # Must have ATP or other nucleotide triphosphate as reactant
        has_ntp = any(
            _is_ntp(participant) for participant in reaction.left_participants
        )
        if not has_ntp:
            return ClassificationResult(
                is_member=False,
                explanation="No nucleotide triphosphate - ligases require ATP/GTP/UTP/CTP",
            )

        # Must produce a spent nucleotide and a free phosphate coproduct.
        has_spent_nucleotide = any(
            _is_spent_nucleotide(participant)
            for participant in reaction.right_participants
        )
        if not has_spent_nucleotide:
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide triphosphate not consumed to diphosphate/monophosphate",
            )

        has_phosphate_product = _has_free_phosphate_product(reaction)
        if not has_phosphate_product:
            return ClassificationResult(
                is_member=False,
                explanation="No free phosphate or diphosphate coproduct",
            )

        # Exclude simple NTP hydrolysis (ATP + H2O -> ADP + Pi)
        has_water = any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants)

        spent_products = _spent_product_keys(reaction)

        # Count substantive substrates after removing energy and bookkeeping species.
        substantive_reactants = [
            p
            for p in reaction.left_participants
            if not _is_bookkeeping_reactant(p, spent_products)
        ]

        if has_water and len(substantive_reactants) == 0:
            # Just NTP + H2O -> products (simple hydrolysis)
            return ClassificationResult(
                is_member=False, explanation="Simple ATP hydrolysis - not ligase"
            )

        # Look for bond formation signatures
        if len(substantive_reactants) >= 2:
            # Multiple substantive substrates with NTP -> bond formation
            return ClassificationResult(
                is_member=True,
                explanation=f"Ligase: NTP-dependent joining of {len(substantive_reactants)} substrates",
            )

        # Check for CO2 fixation (carboxylases)
        has_co2 = any(
            p.chebi_id in {CHEBI_CO2, CHEBI_BICARBONATE}
            for p in reaction.left_participants
        )

        if has_co2 and len(substantive_reactants) >= 1:
            return ClassificationResult(
                is_member=True, explanation="Ligase: NTP-dependent carboxylation"
            )

        # Exclude kinase reactions (simple phosphorylation with single substrate)
        # Pattern: substrate + NTP -> substrate-phosphate + spent nucleotide
        if len(substantive_reactants) == 1:
            # Simple phosphorylation is kinase, not ligase
            return ClassificationResult(
                is_member=False,
                explanation="Single substrate + NTP pattern - likely kinase or cyclase, not broad ligase",
            )

        return ClassificationResult(
            is_member=False, explanation="No clear ligase pattern"
        )


def _has_redox_or_oxygen_participant(reaction: Reaction) -> bool:
    if any(
        participant.chebi_id in REDOX_OR_OXYGEN_CHEBIS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return True

    text = " ".join(
        [reaction.label or ""]
        + [
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        ]
    ).lower()
    return ("reduced [" in text and "oxidized [" in text) or (
        "dithiol" in text and "disulfide" in text
    )


def _is_ntp(participant: Participant) -> bool:
    chebi_id = participant.chebi_id
    if chebi_id in NTP_REACTANTS:
        return True
    name = (participant.name or "").lower()
    return name in {"atp", "gtp", "utp", "ctp"}


def _is_spent_nucleotide(participant: Participant) -> bool:
    chebi_id = participant.chebi_id
    if chebi_id in SPENT_NUCLEOTIDES:
        return True
    name = (participant.name or "").lower()
    return name in {"adp", "amp", "gdp", "gmp", "udp", "ump", "cdp", "cmp"}


def _is_bookkeeping_reactant(
    participant: Participant,
    spent_products: set[str],
) -> bool:
    chebi_id = participant.chebi_id
    if chebi_id in {
        CHEBI_H2O,
        CHEBI_H_PLUS,
        CHEBI_PHOSPHATE,
        CHEBI_DIPHOSPHATE,
        CHEBI_POLYPHOSPHATE,
        CHEBI_CO2,
        CHEBI_BICARBONATE,
    }:
        return True
    if (
        chebi_id in ENERGY_PRODUCT_BY_NTP
        and ENERGY_PRODUCT_BY_NTP[chebi_id] & spent_products
    ):
        return True

    name = (participant.name or "").lower()
    if name in ENERGY_PRODUCT_NAMES_BY_NTP_NAME and (
        ENERGY_PRODUCT_NAMES_BY_NTP_NAME[name] & spent_products
    ):
        return True
    return name in {"atp", "gtp", "utp", "ctp", "water", "h(+)", "phosphate"}


def _spent_product_keys(reaction: Reaction) -> set[str]:
    keys: set[str] = set()
    for participant in reaction.right_participants:
        if participant.chebi_id:
            keys.add(participant.chebi_id)
        if participant.name:
            keys.add(participant.name.lower())
    return keys


def _has_free_phosphate_product(reaction: Reaction) -> bool:
    phosphate_names = {"phosphate", "diphosphate", "polyphosphate"}
    if any(
        participant.chebi_id in FREE_PHOSPHATE_PRODUCTS
        or (participant.name or "").lower() in phosphate_names
        for participant in reaction.right_participants
    ):
        return True

    label_lower = reaction.label.lower() if reaction.label else ""
    label_parts = label_lower.split("=")
    if len(label_parts) < 2:
        return False

    for token in label_parts[1].split("+"):
        normalized = token.strip()
        while normalized and normalized[0].isdigit():
            normalized = normalized[1:].strip()
        if normalized.startswith("n "):
            normalized = normalized[2:].strip()
        if normalized in phosphate_names:
            return True
    return False


def _supported_child_ligase_result(reaction: Reaction) -> ClassificationResult:
    """Return membership from curated level-2 ligase children."""
    from autarch.ontology.ligase_activity_forming_carbon_oxygen_bonds import (
        LigaseActivityFormingCarbonOxygenBonds,
    )
    from autarch.ontology.ligase_forming_carbon_carbon_bonds import (
        LigaseFormingCarbonCarbonBonds,
    )
    from autarch.ontology.ligase_forming_carbon_nitrogen_bonds import (
        LigaseFormingCarbonNitrogenBonds,
    )
    from autarch.ontology.ligase_forming_carbon_sulfur_bonds import (
        LigaseFormingCarbonSulfurBonds,
    )
    from autarch.ontology.ligase_forming_nitrogen_metal_bonds import (
        LigaseFormingNitrogenMetalBonds,
    )
    from autarch.ontology.ligase_forming_phosphoric_ester_bonds import (
        LigaseFormingPhosphoricEsterBonds,
    )

    for child_cls in (
        LigaseActivityFormingCarbonOxygenBonds,
        LigaseFormingCarbonCarbonBonds,
        LigaseFormingCarbonNitrogenBonds,
        LigaseFormingCarbonSulfurBonds,
        LigaseFormingNitrogenMetalBonds,
        LigaseFormingPhosphoricEsterBonds,
    ):
        child_result = child_cls().check_membership(reaction)
        if child_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Ligase parent via "
                    f"{child_cls.__name__}: {child_result.explanation}"
                ),
            )

    return ClassificationResult(
        is_member=False,
        explanation="No supported level-2 ligase child classifier matched",
    )
