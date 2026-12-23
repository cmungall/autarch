"""Hydrolase acting on phosphorus-nitrogen bonds (GO:0016825, EC 3.9.-.-).

Catalysis of the hydrolysis of any phosphorus-nitrogen bond.
These reactions cleave P-N bonds using water, such as phosphoamidase activity.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_PHOSPHATE
from autarch.ontology.hydrolase import Hydrolase

CHEBI_CACHE_PHOSPHATE = "CHEBI:16838"


class HydrolaseActingOnPhosphorusNitrogenBonds(Hydrolase):
    """Catalysis of the hydrolysis of any phosphorus-nitrogen bond.

    Phosphoamidases cleave P-N bonds using water, releasing
    phosphate/phosphonate and an amine.

    Examples include:
    - Phosphoamidase (EC 3.9.1.1)
    - Phosphonamidate hydrolase
    """

    GO_ID = "GO:0016825"  # hydrolase activity, acting on phosphorus-nitrogen bonds
    EC_NUMBER_PREFIX = "3.9.-.-"  # EC prefix for P-N bond hydrolases
    PN_BOND_PATTERN = Chem.MolFromSmarts("[#15]~[#7]")
    WATER_SMILES = {"O", "[H]O[H]", "[OH2]", "O([H])[H]"}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is hydrolysis of a P-N bond.

        Strategy:
        1. Require water on the substrate side
        2. Require an actual phosphorus-nitrogen bond in the substrate
        3. Require fewer P-N bonds and phosphate on the product side
        """
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not P-N bond hydrolysis",
            )

        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No hydrolyzed phosphorus-nitrogen bond detected",
        )

    def _check_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        if not self._has_water(left):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water on the P-N substrate side",
            )

        left_pn_bonds = self._pn_bond_count(left)
        if left_pn_bonds == 0:
            return ClassificationResult(
                is_member=False,
                explanation="No phosphorus-nitrogen bond on the substrate side",
            )

        right_pn_bonds = self._pn_bond_count(right)
        if right_pn_bonds >= left_pn_bonds:
            return ClassificationResult(
                is_member=False,
                explanation="P-N bond count is not reduced across the reaction",
            )

        if not self._has_phosphate_product(right):
            return ClassificationResult(
                is_member=False,
                explanation="No phosphate product from P-N bond hydrolysis",
            )

        return ClassificationResult(
            is_member=True,
            explanation="P-N bond hydrolysis: water cleaves a phosphorus-nitrogen bond",
        )

    @classmethod
    def _pn_bond_count(cls, participants: list[Participant]) -> int:
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None or cls.PN_BOND_PATTERN is None:
                continue
            total += len(mol.GetSubstructMatches(cls.PN_BOND_PATTERN)) * max(
                participant.count, 1
            )
        return total

    @classmethod
    def _has_water(cls, participants: list[Participant]) -> bool:
        return any(
            participant.chebi_id == CHEBI_H2O or participant.smiles in cls.WATER_SMILES
            for participant in participants
        )

    @staticmethod
    def _has_phosphate_product(participants: list[Participant]) -> bool:
        return any(
            participant.chebi_id in {CHEBI_PHOSPHATE, CHEBI_CACHE_PHOSPHATE}
            or (
                participant.name is not None and "phosphate" in participant.name.lower()
            )
            for participant in participants
        )
