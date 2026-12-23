"""phosphoric ester hydrolase activity."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.diphosphoric_monoester_hydrolase import DiphosphoricMonoesterHydrolase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.phosphatase import Phosphatase
from autarch.ontology.phosphoric_diester_hydrolase import PhosphoricDiesterHydrolase
from autarch.ontology.phosphoric_triester_hydrolase import PhosphoricTriesterHydrolase
from autarch.ontology.reaction import ReactionClass

CHEBI_TRIPHOSPHATE = "CHEBI:18036"
ORGANIC_TRIPHOSPHOESTER_PATTERN = Chem.MolFromSmarts(
    "[#6][OX2][PX4](=[OX1])([OX2,OX1-])[OX2][PX4](=[OX1])([OX2,OX1-])[OX2][PX4](=[OX1])([OX2,OX1-])[OX2,OX1-]"
)
PRIMARY_TRIPHOSPHOESTER_PATTERN = Chem.MolFromSmarts(
    "[CH2][OX2][PX4](=[OX1])([OX2,OX1-])[OX2][PX4](=[OX1])([OX2,OX1-])[OX2][PX4](=[OX1])([OX2,OX1-])[OX2,OX1-]"
)
PRIMARY_ALCOHOL_PATTERN = Chem.MolFromSmarts("[CH2][OX2H]")
RING_OXYGEN_PATTERN = Chem.MolFromSmarts("[OX2;r]")


class PhosphoricEsterHydrolase(ReactionClass):
    """phosphoric ester hydrolase activity."""

    GO_ID = "GO:0042578"
    CHILD_CLASSES = (
        Phosphatase,
        PhosphoricDiesterHydrolase,
        PhosphoricTriesterHydrolase,
        DiphosphoricMonoesterHydrolase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(
            reaction,
            cls.CHILD_CLASSES,
        ) or _is_nucleoside_triphosphoester_hydrolysis(
            reaction.left_participants,
            reaction.right_participants,
        )

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Phosphoric ester hydrolase",
        )
        if child_result.is_member:
            return child_result

        if _is_nucleoside_triphosphoester_hydrolysis(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Phosphoric ester hydrolase: water hydrolyzes a nucleoside "
                    "triphosphoester to release triphosphate"
                ),
            )

        if _is_nucleoside_triphosphoester_hydrolysis(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Phosphoric ester hydrolase: water hydrolyzes a nucleoside "
                    "triphosphoester to release triphosphate (reverse reaction orientation)"
                ),
            )

        return child_result


def _is_nucleoside_triphosphoester_hydrolysis(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Detect nucleoside triphosphoester hydrolysis to nucleoside plus triphosphate."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False
    if not any(_is_triphosphate_product(participant) for participant in right):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    right_core = [
        participant
        for participant in right
        if participant.chebi_id != CHEBI_H_PLUS and not _is_triphosphate_product(participant)
    ]
    substrates = [
        participant
        for participant in left_core
        if _carbon_count(participant) > 0 and _phosphorus_count(participant) == 3
    ]
    organic_products = [
        participant
        for participant in right_core
        if _carbon_count(participant) > 0
    ]
    if len(substrates) != 1 or len(organic_products) != 1:
        return False

    substrate = substrates[0]
    product = organic_products[0]
    if not _matches(substrate, ORGANIC_TRIPHOSPHOESTER_PATTERN):
        return False
    if not _matches(substrate, PRIMARY_TRIPHOSPHOESTER_PATTERN):
        return False
    if _phosphorus_count(product) != 0:
        return False
    if _carbon_count(product) != _carbon_count(substrate):
        return False
    if not _matches(product, PRIMARY_ALCOHOL_PATTERN):
        return False
    return (
        _nitrogen_count(substrate) >= 2
        and _matches(substrate, RING_OXYGEN_PATTERN)
        and _matches(product, RING_OXYGEN_PATTERN)
    )


def _is_triphosphate_product(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_TRIPHOSPHATE or (
        _phosphorus_count(participant) == 3 and _carbon_count(participant) == 0
    )


def _matches(participant: Participant, pattern: Chem.Mol | None) -> bool:
    mol = participant.get_mol()
    return mol is not None and pattern is not None and mol.HasSubstructMatch(pattern)


def _carbon_count(participant: Participant) -> int:
    return _atom_count(participant, 6)


def _nitrogen_count(participant: Participant) -> int:
    return _atom_count(participant, 7)


def _phosphorus_count(participant: Participant) -> int:
    return _atom_count(participant, 15)


def _atom_count(participant: Participant, atomic_num: int) -> int:
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_num)
