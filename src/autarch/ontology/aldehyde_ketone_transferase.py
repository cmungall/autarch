"""Aldehyde/ketone transferase reaction classification.

Transferases that transfer aldehyde or ketonic groups (EC 2.2).
This includes transketolases and transaldolases that transfer
2-carbon or 3-carbon ketol/aldol units between sugar phosphates.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
)
from autarch.ontology.lipid_utils import carbon_count, phosphate_count
from autarch.ontology.transferase import Transferase

CHEBI_FLUOROACETALDEHYDE = "CHEBI:14272"
CHEBI_L_THREONINE = "CHEBI:57926"
CHEBI_FLUOROTHREONINE = "CHEBI:57264"
CHEBI_ACETALDEHYDE = "CHEBI:15343"

ALPHA_KETO_DONORS = {
    "CHEBI:15361",  # pyruvate
    "CHEBI:16810",  # 2-oxoglutarate
    "CHEBI:16763",  # 2-oxobutanoate
}
NUCLEOTIDE_IDS = {
    CHEBI_ATP,
    CHEBI_ADP,
    CHEBI_AMP,
}
REDOX_IDS = {
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_O2,
}
REDOX_OR_ACYL_CARRIER_MARKERS = (
    "coa",
    "ferredoxin",
    "lipoyl",
    "oxidized",
    "protein",
    "reduced",
)
SUGAR_CARBONYL_TRANSFER_MARKERS = (
    "acetaldehyde",
    "acetoin",
    "dihydroxyacetone",
    "erythrose",
    "formaldehyde",
    "fructose",
    "glyceraldehyde",
    "heptulose",
    "ribose",
    "sedoheptulose",
    "xylulose",
)


class AldehydeKetoneTransferase(Transferase):
    """Catalysis of the transfer of an aldehyde or ketonic group from one compound (donor) to another (acceptor)."""

    GO_ID = "GO:0016744"  # transketolase or transaldolase activity
    EC_NUMBER_PREFIX = "2.2.-.-"  # Transferring aldehyde or ketonic groups

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an aldehyde/ketone transferase.

        Strategy:
        1. Reject transport and cofactor-driven kinase/redox contexts
        2. Detect sugar-phosphate carbonyl redistribution
        3. Detect decarboxylative alpha-keto acid condensation
        4. Detect the fluorothreonine transaldolase exchange
        """

        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not aldehyde/ketone transfer",
            )

        if _has_blocked_cofactor_context(reaction):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Kinase/redox/acyl-carrier context - not aldehyde/ketone transfer"
                ),
            )

        if _has_sugar_phosphate_carbonyl_exchange(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Aldehyde/ketone transferase: sugar-phosphate carbonyl "
                    "exchange with conserved carbon and phosphate balance"
                ),
            )

        if _has_decarboxylative_alpha_keto_condensation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Aldehyde/ketone transferase: alpha-keto donor condenses "
                    "with an acceptor with carbon dioxide release"
                ),
            )

        if _has_fluorothreonine_transaldolase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Aldehyde/ketone transferase: fluoroacetaldehyde and "
                    "threonine exchange to fluorothreonine and acetaldehyde"
                ),
            )

        return ClassificationResult(
            is_member=False,
            explanation="No aldehyde/ketone transfer indicators detected",
        )


def _has_sugar_phosphate_carbonyl_exchange(reaction: Reaction) -> bool:
    """Return True for transketolase/transaldolase sugar-phosphate exchange."""
    left = _reactive_participants(reaction.left_participants)
    right = _reactive_participants(reaction.right_participants)
    all_participants = left + right

    if _has_blocked_cofactor_context(reaction) or _has_co2(all_participants):
        return False
    if any(participant.chebi_id == CHEBI_H2O for participant in all_participants):
        return False
    if len(left) != 2 or len(right) != 2:
        return False
    if sum(carbon_count(participant) for participant in left) != sum(
        carbon_count(participant) for participant in right
    ):
        return False
    if sum(phosphate_count(participant) for participant in left) != sum(
        phosphate_count(participant) for participant in right
    ):
        return False
    if sum(phosphate_count(participant) for participant in all_participants) < 2:
        return False
    if sorted(carbon_count(participant) for participant in left) == sorted(
        carbon_count(participant) for participant in right
    ):
        return False

    label = (reaction.label or "").lower()
    marker_count = sum(
        1 for marker in SUGAR_CARBONYL_TRANSFER_MARKERS if marker in label
    )
    return marker_count >= 2


def _has_decarboxylative_alpha_keto_condensation(reaction: Reaction) -> bool:
    """Return True for EC 2.2 alpha-keto donor condensations with CO2 release."""
    left = _reactive_participants(reaction.left_participants)
    right = _reactive_participants(reaction.right_participants)

    if _has_blocked_cofactor_context(reaction):
        return False
    if any(participant.chebi_id == CHEBI_H2O for participant in left + right):
        return False
    if not _has_co2(right):
        return False

    left_organic = [
        participant for participant in left if carbon_count(participant) > 0
    ]
    right_organic = [
        participant
        for participant in right
        if participant.chebi_id != CHEBI_CO2 and carbon_count(participant) > 0
    ]
    if len(left_organic) != 2 or len(right_organic) != 1:
        return False
    if not any(
        participant.chebi_id in ALPHA_KETO_DONORS for participant in left_organic
    ):
        return False

    return sum(carbon_count(participant) for participant in left_organic) - 1 == (
        carbon_count(right_organic[0])
    )


def _has_fluorothreonine_transaldolase_context(reaction: Reaction) -> bool:
    """Return True for fluoroacetaldehyde transfer onto threonine."""
    left_ids = {participant.chebi_id for participant in reaction.left_participants}
    right_ids = {participant.chebi_id for participant in reaction.right_participants}
    return {CHEBI_FLUOROACETALDEHYDE, CHEBI_L_THREONINE} <= left_ids and {
        CHEBI_FLUOROTHREONINE,
        CHEBI_ACETALDEHYDE,
    } <= right_ids


def _has_blocked_cofactor_context(reaction: Reaction) -> bool:
    """Return True for nearby kinase, redox, or carrier chemistry."""
    participants = reaction.left_participants + reaction.right_participants
    if any(
        participant.chebi_id in NUCLEOTIDE_IDS | REDOX_IDS
        for participant in participants
    ):
        return True
    return any(
        any(
            marker in _participant_text(participant)
            for marker in REDOX_OR_ACYL_CARRIER_MARKERS
        )
        for participant in participants
    )


def _reactive_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants excluding hydron bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]


def _has_co2(participants: list[Participant]) -> bool:
    """Return True when carbon dioxide is present."""
    return any(
        participant.chebi_id == CHEBI_CO2
        or "carbon dioxide" in _participant_text(participant)
        for participant in participants
    )


def _participant_text(participant: Participant) -> str:
    return f"{participant.name or ''} {participant.chebi_id or ''}".lower()
