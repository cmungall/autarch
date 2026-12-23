"""Hydrolase acting on carbon-phosphorus bonds (GO:0016827, EC 3.11.-.-).

Catalysis of the hydrolysis of any carbon-phosphorus bond.
These reactions cleave C-P bonds (phosphonate bonds) using water.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_PHOSPHATE
from autarch.ontology.hydrolase import Hydrolase


# Label patterns indicating true C-P phosphonate hydrolysis when structure is unavailable.
# Avoid the broad "phosphonato" ChEBI stem: phosphate esters are named that way too.
CP_LABEL_PATTERNS = [
    "phosphonoacetaldehyde",
    "phosphonoacetate",
    "phosphonopyruvate",
    "carbon-phosphorus",
    "c-p bond",
    "phosphonoformate",
    "phosphonomethyl",
    "aminoethylphosphonate",
]

PHOSPHATE_PRODUCT_IDS = {
    CHEBI_PHOSPHATE,
    "CHEBI:16838",  # RHEA orthophosphate frequently appears as polyphosphate
    "CHEBI:18367",
}


class HydrolaseActingOnCarbonPhosphorusBonds(Hydrolase):
    """Catalysis of the hydrolysis of any carbon-phosphorus bond.

    These enzymes cleave C-P bonds (phosphonate bonds) using water.
    Phosphonates contain a direct C-P bond, unlike phosphate esters
    which have C-O-P linkages.

    Examples include:
    - Phosphonoacetaldehyde hydrolase (EC 3.11.1.1)
    - Phosphonoacetate hydrolase (EC 3.11.1.2)
    - Phosphonopyruvate hydrolase (EC 3.11.1.3)
    """

    GO_ID = "GO:0016827"  # hydrolase activity, acting on carbon-phosphorus bonds
    EC_NUMBER_PREFIX = "3.11.-.-"  # EC prefix for C-P bond hydrolases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is hydrolysis of a C-P bond.

        Strategy:
        1. Must be a hydrolase (water-mediated bond cleavage)
        2. Substrate must contain a direct C-P bond
        3. Products must include phosphate and have fewer direct C-P bonds
        4. Fall back to narrow phosphono labels only when structure is unavailable
        """
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase reaction: {parent_result.explanation}",
            )

        structural_result = self._check_structural_cp_hydrolysis(
            reaction.left_participants,
            reaction.right_participants,
        )
        if structural_result is not None:
            return structural_result

        substrate_label = (reaction.label.split("=")[0] if reaction.label else "").lower()
        matched_label = next(
            (pattern for pattern in CP_LABEL_PATTERNS if pattern in substrate_label),
            None,
        )
        if matched_label and self._has_phosphate_product(reaction.right_participants):
            return ClassificationResult(
                is_member=True,
                explanation=f"C-P bond hydrolysis: narrow phosphono label '{matched_label}'",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No evidence of C-P bond hydrolysis",
        )

    @classmethod
    def _check_structural_cp_hydrolysis(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult | None:
        """Recognize hydrolysis that removes a direct carbon-phosphorus bond."""
        structural_participants = [
            participant
            for participant in left_participants + right_participants
            if participant.get_mol() is not None
        ]
        if not structural_participants:
            return None

        if not any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Structural C-P hydrolase rule requires water",
            )

        if not cls._has_phosphate_product(right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Structural C-P hydrolase rule requires phosphate release",
            )

        ignored_ids = {CHEBI_H2O, CHEBI_H_PLUS} | PHOSPHATE_PRODUCT_IDS
        left_cp_bonds = cls._direct_cp_bond_count(
            [
                participant
                for participant in left_participants
                if participant.chebi_id not in ignored_ids
            ]
        )
        right_cp_bonds = cls._direct_cp_bond_count(
            [
                participant
                for participant in right_participants
                if participant.chebi_id not in ignored_ids
            ]
        )

        if left_cp_bonds > 0 and right_cp_bonds < left_cp_bonds:
            return ClassificationResult(
                is_member=True,
                explanation="C-P bond hydrolysis: direct carbon-phosphorus bond is cleaved",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No direct carbon-phosphorus bond is hydrolyzed",
        )

    @classmethod
    def _direct_cp_bond_count(cls, participants: list[Participant]) -> int:
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += cls._direct_cp_bond_count_in_mol(mol) * max(participant.count, 1)
        return total

    @staticmethod
    def _direct_cp_bond_count_in_mol(mol: Chem.Mol) -> int:
        return sum(
            1
            for bond in mol.GetBonds()
            if {bond.GetBeginAtom().GetAtomicNum(), bond.GetEndAtom().GetAtomicNum()}
            == {6, 15}
        )

    @staticmethod
    def _has_phosphate_product(participants: list[Participant]) -> bool:
        return any(
            participant.chebi_id in PHOSPHATE_PRODUCT_IDS
            or (
                participant.name is not None
                and "phosphate" in participant.name.lower()
                and "phosphonat" not in participant.name.lower()
            )
            for participant in participants
        )
