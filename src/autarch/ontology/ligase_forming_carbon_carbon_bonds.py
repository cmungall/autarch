"""Ligase forming carbon-carbon bonds classification.

EC 6.4 ligases catalyze ATP-dependent carboxylation reactions,
incorporating CO2/bicarbonate into organic substrates to form C-C bonds.
Most are biotin-dependent carboxylases.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.ligase import Ligase
from autarch.ontology.lipid_utils import carbon_count

# Bicarbonate (hydrogencarbonate)
CHEBI_BICARBONATE = "CHEBI:17544"

_LEFT_NON_BRANCH_CHEBIS = {
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_BICARBONATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
}

_RIGHT_NON_BRANCH_CHEBIS = {
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
}

_NON_CC_CARBOXYLATION_PRODUCT_MARKERS = (
    "biotin",
    "carbamoyl",
    "carboxyamino",
    "carboxylatoamino",
    "urea-1-carboxylate",
)


class LigaseFormingCarbonCarbonBonds(Ligase):
    """ligase activity, forming carbon-carbon bonds

    ATP-dependent carboxylation reactions that incorporate CO2 or bicarbonate
    into organic substrates to form new C-C bonds.

    Examples:
    - Pyruvate carboxylase: pyruvate + CO2 + ATP -> oxaloacetate + ADP + Pi
    - Acetyl-CoA carboxylase: acetyl-CoA + CO2 + ATP -> malonyl-CoA + ADP + Pi
    - Propionyl-CoA carboxylase: propionyl-CoA + CO2 + ATP -> methylmalonyl-CoA + ADP + Pi

    Most EC 6.4 enzymes are biotin-dependent carboxylases.
    """

    GO_ID = "GO:0016885"  # ligase activity, forming carbon-carbon bonds
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "6.4.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a C-C bond-forming ligase.

        Strategy:
        1. Must be a ligase (ATP-dependent bond formation)
        2. Must have CO2 or bicarbonate as reactant (carboxylation)
        3. Must have a conserved organic substrate/product branch that gains
           exactly one carbon
        """
        # First check if it's a ligase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a ligase: {parent_result.explanation}",
            )

        # Check for CO2 or bicarbonate as reactant
        has_co2 = any(
            p.chebi_id in {CHEBI_CO2, CHEBI_BICARBONATE}
            for p in reaction.left_participants
        )

        if has_co2:
            if not _has_plus_one_carbon_branch(reaction):
                return ClassificationResult(
                    is_member=False,
                    explanation="No conserved organic branch with +1 carbon carboxylation",
                )

            # Check if CoA substrate is involved (CoA carboxylases)
            has_coa = any(
                p.chebi_id == CHEBI_COA or (p.name and "coa" in p.name.lower())
                for p in reaction.left_participants
            )
            substrate_type = "CoA carboxylation" if has_coa else "carboxylation"
            return ClassificationResult(
                is_member=True,
                explanation=f"C-C ligase: ATP-dependent {substrate_type} (CO2 fixation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No CO2/bicarbonate substrate - not a C-C bond-forming ligase",
        )


def _has_plus_one_carbon_branch(reaction: Reaction) -> bool:
    """Return True when a conserved organic branch gains one carbon."""
    left_core = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in _LEFT_NON_BRANCH_CHEBIS
        and not _is_wildcard_polymer_branch(participant)
        and carbon_count(participant) >= 2
    ]
    right_core = [
        participant
        for participant in reaction.right_participants
        if participant.chebi_id not in _RIGHT_NON_BRANCH_CHEBIS
        and not _is_wildcard_polymer_branch(participant)
        and carbon_count(participant) >= 2
        and not _is_non_cc_carboxylation_product(participant)
    ]

    return any(
        carbon_count(product) == carbon_count(substrate) + 1
        for substrate in left_core
        for product in right_core
    )


def _is_non_cc_carboxylation_product(participant: Participant) -> bool:
    """Return True for ATP-dependent carboxylations outside C-C ligase chemistry."""
    name = (participant.name or "").lower()
    return any(marker in name for marker in _NON_CC_CARBOXYLATION_PRODUCT_MARKERS)


def _is_wildcard_polymer_branch(participant: Participant) -> bool:
    """Return True for attachment-site polymer branches rather than free substrates."""
    return (
        "*" in (participant.smiles or "")
        or "protein" in (participant.name or "").lower()
    )
