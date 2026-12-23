"""aldehyde dehydrogenase [NAD(P)+] activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import is_aldehyde, is_carboxylic_acid
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from rdkit import Chem

from autarch.ontology.acting_on_the_aldehyde_or_oxo_group_of_donors_with_nad_or_nadp_as_acceptor import (
    ActingOnTheAldehydeOrOxoGroupOfDonorsWithNADOrNADPAsAcceptor,
)
from autarch.ontology.lipid_utils import carbon_count
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor,
)


class AldehydeDehydrogenaseNADOrNADP(ExplicitGoAggregate):
    """aldehyde dehydrogenase [NAD(P)+] activity."""

    GO_ID = "GO:0004030"
    CONCEPT_PHRASE = "aldehyde dehydrogenase [NAD(P)+] activity"
    CHILD_CLASSES = (ActingOnTheAldehydeOrOxoGroupOfDonorsWithNADOrNADPAsAcceptor,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        broad_result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
            reaction
        )
        if not broad_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an NAD(P)+ aldehyde/oxo oxidoreductase: {broad_result.explanation}",
            )

        left_core = self._core_participants(reaction.left_participants)
        right_core = self._core_participants(reaction.right_participants)
        aldehyde_donors = [
            participant
            for participant in left_core
            if self._is_aldehyde_donor(participant)
        ]
        if not aldehyde_donors:
            return ClassificationResult(
                is_member=False,
                explanation="Aldehyde dehydrogenase requires an aldehyde donor rather than formate or an oxo-acid",
            )
        if not self._has_oxidized_product_for_donor(aldehyde_donors, right_core):
            return ClassificationResult(
                is_member=False,
                explanation="Aldehyde dehydrogenase requires oxidation to a carbon-conserved carboxylate, acyl phosphate, or acyl thioester product",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Aldehyde dehydrogenase [NAD(P)+] activity: aldehyde donor oxidized to carboxylate, acyl phosphate, or acyl thioester",
        )

    @staticmethod
    def _core_participants(participants: list[Participant]) -> list[Participant]:
        return [
            participant
            for participant in participants
            if participant.chebi_id
            not in OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor.SPECTATOR_CHEBIS
        ]

    @staticmethod
    def _is_aldehyde_donor(participant: Participant) -> bool:
        if not participant.smiles:
            return False
        if OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor._is_formate_like(
            participant
        ):
            return False
        return is_aldehyde(participant.smiles, participant.chebi_id)

    @classmethod
    def _has_oxidized_product_for_donor(
        cls, donors: list[Participant], products: list[Participant]
    ) -> bool:
        for donor in donors:
            donor_carbons = carbon_count(donor)
            if any(
                cls._is_carbon_conserved_oxidized_product(product, donor_carbons)
                for product in products
            ):
                return True
        return False

    @classmethod
    def _is_carbon_conserved_oxidized_product(
        cls, product: Participant, donor_carbons: int
    ) -> bool:
        if product.is_thioester():
            return donor_carbons in cls._thioester_acyl_carbon_counts(product)
        return (
            cls._is_carboxylate_product(product)
            or OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor._is_acyl_phosphate_product(
                product
            )
        ) and carbon_count(product) == donor_carbons

    @classmethod
    def _thioester_acyl_carbon_counts(cls, participant: Participant) -> set[int]:
        mol = participant.get_mol()
        if mol is None:
            return set()
        counts: set[int] = set()
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() != 6:
                continue
            sulfur_neighbors = [
                neighbor
                for neighbor in atom.GetNeighbors()
                if neighbor.GetAtomicNum() == 16
                and cls._bond_type(mol, atom.GetIdx(), neighbor.GetIdx())
                == Chem.BondType.SINGLE
            ]
            if sulfur_neighbors and cls._has_carbonyl_oxygen(mol, atom.GetIdx()):
                for sulfur in sulfur_neighbors:
                    counts.add(
                        cls._carbon_count_excluding_bond(
                            mol, atom.GetIdx(), sulfur.GetIdx()
                        )
                    )
        return counts

    @staticmethod
    def _has_carbonyl_oxygen(mol: Chem.Mol, carbon_idx: int) -> bool:
        carbon = mol.GetAtomWithIdx(carbon_idx)
        return any(
            neighbor.GetAtomicNum() == 8
            and mol.GetBondBetweenAtoms(carbon_idx, neighbor.GetIdx()).GetBondType()
            == Chem.BondType.DOUBLE
            for neighbor in carbon.GetNeighbors()
        )

    @staticmethod
    def _carbon_count_excluding_bond(
        mol: Chem.Mol, start_idx: int, blocked_neighbor_idx: int
    ) -> int:
        blocked_edge = frozenset({start_idx, blocked_neighbor_idx})
        visited: set[int] = set()
        stack = [start_idx]
        count = 0
        while stack:
            atom_idx = stack.pop()
            if atom_idx in visited:
                continue
            visited.add(atom_idx)
            atom = mol.GetAtomWithIdx(atom_idx)
            if atom.GetAtomicNum() == 6:
                count += 1
            for bond in atom.GetBonds():
                neighbor_idx = bond.GetOtherAtomIdx(atom_idx)
                if frozenset({atom_idx, neighbor_idx}) == blocked_edge:
                    continue
                if neighbor_idx not in visited:
                    stack.append(neighbor_idx)
        return count

    @staticmethod
    def _bond_type(
        mol: Chem.Mol, begin_idx: int, end_idx: int
    ) -> Chem.rdchem.BondType | None:
        bond = mol.GetBondBetweenAtoms(begin_idx, end_idx)
        if bond is None:
            return None
        return bond.GetBondType()

    @staticmethod
    def _is_carboxylate_product(participant: Participant) -> bool:
        return bool(
            participant.smiles
            and is_carboxylic_acid(participant.smiles, participant.chebi_id)
        )
