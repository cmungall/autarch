"""Oxidoreductase acting on phosphorus or arsenic reaction classification.

EC 1.20: Oxidoreductases acting on phosphorus or arsenic in donors.
These enzymes catalyze redox reactions where the donor contains phosphorus
or arsenic. Examples include arsenate reductase (glutaredoxin),
phosphonate dehydrogenase, and arsenite oxidase.

Key features:
- Arsenate/arsenite interconversion (arsenic redox)
- Phosphonate oxidation (C-P bond cleavage with electron transfer)
- Hypophosphite oxidation
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase

# Arsenic species
CHEBI_ARSENATE = "CHEBI:22633"  # arsenate
CHEBI_ARSENATE_ALT = "CHEBI:48597"  # arsenate(2-) in RHEA cache
CHEBI_ARSENITE = "CHEBI:29242"  # arsenite
CHEBI_METHYLARSONATE = "CHEBI:33409"
CHEBI_METHYLARSONOUS_ACID = "CHEBI:17826"

ARSENATE_IDS = {CHEBI_ARSENATE, CHEBI_ARSENATE_ALT}


class OxidoreductaseActingOnPhosphorusOrArsenic(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which phosphorus or arsenic in the donor group acts as hydrogen or electron donor and reduces an acceptor."""

    GO_ID = "GO:0030613"  # oxidoreductase activity, acting on phosphorus or arsenic in donors
    EC_NUMBER_PREFIX = "1.20.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on phosphorus or arsenic.

        Strategy:
        1. Must be an oxidoreductase (parent class check)
        2. Look for arsenate/arsenite or phosphonate as participants
        3. Label-based detection for key substrate names
        """
        if _has_supported_arsenic_redox_pair(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Phosphorus/arsenic oxidoreductase: arsenic redox pair",
            )

        # First check parent
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        all_participants = reaction.left_participants + reaction.right_participants
        label_lower = reaction.label.lower() if reaction.label else ""

        # Check for arsenate/arsenite by ChEBI ID
        has_arsenic_chebi = any(
            p.chebi_id in ARSENATE_IDS or p.chebi_id == CHEBI_ARSENITE
            for p in all_participants
        )

        # Label-based detection for arsenic and phosphorus donors
        arsenic_phosphorus_labels = [
            "arsenate",
            "arsenite",
            "phosphonate",
            "hypophosphite",
            "phosphite",
        ]
        has_label_match = any(pat in label_lower for pat in arsenic_phosphorus_labels)

        if has_arsenic_chebi:
            return ClassificationResult(
                is_member=True,
                explanation="Phosphorus/arsenic oxidoreductase: arsenate/arsenite redox",
            )

        if has_label_match:
            return ClassificationResult(
                is_member=True,
                explanation=f"Phosphorus/arsenic oxidoreductase: label match in '{label_lower}'",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No phosphorus or arsenic donor involvement detected",
        )


def _has_supported_arsenic_redox_pair(reaction: Reaction) -> bool:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)
    return _has_arsenate_arsenite_pair(
        left_ids, right_ids
    ) or _has_methylarsonate_redox_pair(left_ids, right_ids)


def _has_arsenate_arsenite_pair(left_ids: set[str], right_ids: set[str]) -> bool:
    has_arsenate_left = bool(left_ids & ARSENATE_IDS)
    has_arsenate_right = bool(right_ids & ARSENATE_IDS)
    has_arsenite_left = CHEBI_ARSENITE in left_ids
    has_arsenite_right = CHEBI_ARSENITE in right_ids
    return (has_arsenate_left and has_arsenite_right) or (
        has_arsenite_left and has_arsenate_right
    )


def _has_methylarsonate_redox_pair(left_ids: set[str], right_ids: set[str]) -> bool:
    return (
        CHEBI_METHYLARSONATE in left_ids
        and CHEBI_METHYLARSONOUS_ACID in right_ids
        or CHEBI_METHYLARSONOUS_ACID in left_ids
        and CHEBI_METHYLARSONATE in right_ids
    )


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {participant.chebi_id for participant in participants if participant.chebi_id}
