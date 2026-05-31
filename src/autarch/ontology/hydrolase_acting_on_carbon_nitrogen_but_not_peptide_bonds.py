"""Hydrolase activity acting on carbon-nitrogen but not peptide bonds."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.deaminase import Deaminase
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_cyclic_amides import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmides,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_cyclic_amidines import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_linear_amides import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_linear_amidines import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmidines,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_nitriles import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInNitriles,
)

ALDEHYDE_PATTERN = Chem.MolFromSmarts("[CX3H1](=O)")
PRIMARY_AMINE_PATTERN = Chem.MolFromSmarts("[NX3H2,NX4H3+]")


class HydrolaseActingOnCarbonNitrogenButNotPeptideBonds(Hydrolase):
    """Hydrolase acting on carbon-nitrogen but not peptide bonds.

    This broad EC 3.5 parent delegates to supported, narrower EC 3.5 child
    classifiers. Unsupported C-N hydrolase families are left as informative
    false negatives rather than using a loose generic amidase fallback.
    """

    GO_ID = "GO:0016810"
    EC_NUMBER_PREFIX = "3.5.-.-"
    CHILD_CLASSES = (
        Deaminase,
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides,
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmides,
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmidines,
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines,
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInNitriles,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check supported child classifiers for C-N hydrolase chemistry."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not C-N hydrolase chemistry",
            )

        for child_class in self.CHILD_CLASSES:
            child_result = child_class().check_membership(reaction)
            if child_result.is_member:
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        f"C-N hydrolase via {child_class.__name__}: "
                        f"{child_result.explanation}"
                    ),
                )

        if _has_triazine_dealkylation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-N hydrolase: hydrolytic triazine dealkylation replaces an "
                    "exocyclic alkylamino substituent with oxygen"
                ),
            )

        if _has_riboflavin_side_chain_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-N hydrolase: riboflavin side-chain hydrolysis releases "
                    "ribitol from a lumichrome-like heterocycle"
                ),
            )

        if _has_thiamine_bridge_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-N hydrolase: thiamine bridge hydrolysis splits the "
                    "thiazole and aminopyrimidine heterocycles"
                ),
            )

        if _has_alkaloid_iminium_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-N hydrolase: alkaloid iminium hydrolysis gives separate "
                    "aldehyde and arylamine products"
                ),
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported C-N hydrolase child classifier matched",
        )


def _has_triazine_dealkylation(reaction: Reaction) -> bool:
    """Return true for atrazine-family hydrolytic C-N dealkylation."""
    return _check_triazine_dealkylation_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _check_triazine_dealkylation_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _check_triazine_dealkylation_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Evaluate one hydrolytic triazine dealkylation orientation."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    right_core = [
        participant for participant in right if participant.chebi_id != CHEBI_H_PLUS
    ]
    if len(left_core) != 1 or len(right_core) != 2:
        return False

    substrate = left_core[0]
    triazine_products = [
        participant for participant in right_core if _has_triazine_ring(participant)
    ]
    amine_products = [
        participant for participant in right_core if _is_small_alkylamine(participant)
    ]
    if not _has_triazine_ring(substrate):
        return False
    if len(triazine_products) != 1 or len(amine_products) != 1:
        return False

    product = triazine_products[0]
    amine = amine_products[0]
    if _atom_count(product, 6) >= _atom_count(substrate, 6):
        return False
    if _atom_count(product, 8) != _atom_count(substrate, 8) + 1:
        return False
    if _atom_count(substrate, 6) != _atom_count(product, 6) + _atom_count(amine, 6):
        return False
    return _atom_count(substrate, 7) == _atom_count(product, 7) + _atom_count(amine, 7)


def _has_triazine_ring(participant: Participant) -> bool:
    """Return true when a participant contains a 1,3,5-triazine-like ring."""
    mol = participant.get_mol()
    if mol is None:
        return False
    for ring in mol.GetRingInfo().AtomRings():
        atom_numbers = [
            mol.GetAtomWithIdx(atom_idx).GetAtomicNum() for atom_idx in ring
        ]
        if (
            len(atom_numbers) == 6
            and atom_numbers.count(6) == 3
            and atom_numbers.count(7) == 3
        ):
            return True
    return False


def _is_small_alkylamine(participant: Participant) -> bool:
    """Return true for a small carbon-containing amine leaving group."""
    mol = participant.get_mol()
    if mol is None or mol.GetRingInfo().NumRings() != 0:
        return False
    return (
        1 <= _atom_count(participant, 6) <= 4
        and _atom_count(participant, 7) == 1
        and _atom_count(participant, 8) == 0
        and _atom_count(participant, 15) == 0
        and _atom_count(participant, 16) == 0
    )


def _atom_count(participant: Participant, atomic_number: int) -> int:
    """Count atoms with fixed stoichiometric multiplication."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(
        1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number
    ) * max(participant.count, 1)


def _has_riboflavin_side_chain_hydrolysis(reaction: Reaction) -> bool:
    """Return true for hydrolytic cleavage of riboflavin to lumichrome/ribitol."""
    return _check_riboflavin_side_chain_hydrolysis_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _check_riboflavin_side_chain_hydrolysis_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _check_riboflavin_side_chain_hydrolysis_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Evaluate one riboflavin side-chain hydrolysis orientation."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False

    left_core = _left_core_participants(left)
    right_core = _right_core_participants(right)
    if len(left_core) != 1 or len(right_core) != 2:
        return False

    substrate = left_core[0]
    if not (
        _atom_count(substrate, 6) >= 15
        and _atom_count(substrate, 7) >= 4
        and _atom_count(substrate, 8) >= 5
        and _ring_count(substrate) >= 3
    ):
        return False

    polyols = [product for product in right_core if _is_acyclic_pentitol(product)]
    heterocycles = [product for product in right_core if _is_lumichrome_like(product)]
    return (
        len(polyols) == 1
        and len(heterocycles) == 1
        and _atom_balanced_after_water_addition(substrate, right_core)
    )


def _has_thiamine_bridge_hydrolysis(reaction: Reaction) -> bool:
    """Return true for hydrolytic cleavage of thiamine into its two rings."""
    return _check_thiamine_bridge_hydrolysis_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _check_thiamine_bridge_hydrolysis_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _check_thiamine_bridge_hydrolysis_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Evaluate one thiamine bridge hydrolysis orientation."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False

    left_core = _left_core_participants(left)
    right_core = _right_core_participants(right)
    if len(left_core) != 1 or len(right_core) != 2:
        return False

    substrate = left_core[0]
    if not (
        _atom_count(substrate, 6) == 12
        and _atom_count(substrate, 7) >= 4
        and _atom_count(substrate, 8) == 1
        and _atom_count(substrate, 16) == 1
        and _ring_count(substrate) >= 2
    ):
        return False

    thiazoles = [product for product in right_core if _is_thiazole_alcohol(product)]
    pyrimidines = [
        product for product in right_core if _is_aminopyrimidine_alcohol(product)
    ]
    return (
        len(thiazoles) == 1
        and len(pyrimidines) == 1
        and _atom_balanced_after_water_addition(substrate, right_core)
    )


def _has_alkaloid_iminium_hydrolysis(reaction: Reaction) -> bool:
    """Return true for alkaloid C-N hydrolysis to carbonyl and amine products."""
    return _check_alkaloid_iminium_hydrolysis_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _check_alkaloid_iminium_hydrolysis_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _check_alkaloid_iminium_hydrolysis_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Evaluate one alkaloid iminium hydrolysis orientation."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False

    left_core = _left_core_participants(left)
    right_core = _right_core_participants(right)
    if len(left_core) != 1 or len(right_core) != 2:
        return False

    substrate = left_core[0]
    if (
        _atom_count(substrate, 6) < 12
        or _atom_count(substrate, 7) < 1
        or _ring_count(substrate) < 2
    ):
        return False

    aldehydes = [
        product
        for product in right_core
        if _has_substructure(product, ALDEHYDE_PATTERN)
        and _atom_count(product, 6) >= 6
        and _atom_count(product, 7) == 0
    ]
    arylamines = [
        product
        for product in right_core
        if _has_substructure(product, PRIMARY_AMINE_PATTERN)
        and 1 <= _atom_count(product, 7) <= 2
        and _atom_count(product, 6) >= 6
        and _ring_count(product) >= 1
    ]
    return (
        len(aldehydes) == 1
        and len(arylamines) == 1
        and _atom_balanced_after_water_addition(substrate, right_core)
    )


def _left_core_participants(participants: list[Participant]) -> list[Participant]:
    """Remove water and hydron spectators from the hydrolytic substrate side."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]


def _right_core_participants(participants: list[Participant]) -> list[Participant]:
    """Remove hydron spectators from the hydrolysis product side."""
    return [
        participant
        for participant in participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]


def _atom_balanced_after_water_addition(
    substrate: Participant,
    products: list[Participant],
) -> bool:
    """Return true when products equal substrate plus one water oxygen."""
    for atomic_number in (6, 7, 15, 16):
        if _atom_count(substrate, atomic_number) != sum(
            _atom_count(product, atomic_number) for product in products
        ):
            return False
    return _atom_count(substrate, 8) + 1 == sum(
        _atom_count(product, 8) for product in products
    )


def _is_acyclic_pentitol(participant: Participant) -> bool:
    """Return true for ribitol-like acyclic C5 polyols."""
    return (
        _ring_count(participant) == 0
        and _atom_count(participant, 6) == 5
        and _atom_count(participant, 8) == 5
        and _atom_count(participant, 7) == 0
        and _atom_count(participant, 15) == 0
        and _atom_count(participant, 16) == 0
    )


def _is_lumichrome_like(participant: Participant) -> bool:
    """Return true for the N-rich fused heterocycle retained from riboflavin."""
    return (
        _ring_count(participant) >= 3
        and _atom_count(participant, 6) >= 10
        and _atom_count(participant, 7) >= 4
        and _atom_count(participant, 8) >= 2
    )


def _is_thiazole_alcohol(participant: Participant) -> bool:
    """Return true for the thiazole alcohol product of thiamine cleavage."""
    return (
        _ring_count(participant) == 1
        and _atom_count(participant, 7) == 1
        and _atom_count(participant, 8) == 1
        and _atom_count(participant, 16) == 1
    )


def _is_aminopyrimidine_alcohol(participant: Participant) -> bool:
    """Return true for the aminopyrimidine alcohol product of thiamine cleavage."""
    return (
        _ring_count(participant) == 1
        and _atom_count(participant, 7) >= 3
        and _atom_count(participant, 8) == 1
        and _atom_count(participant, 16) == 0
    )


def _ring_count(participant: Participant) -> int:
    """Count rings in a participant structure."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return mol.GetRingInfo().NumRings()


def _has_substructure(participant: Participant, pattern: Chem.Mol | None) -> bool:
    """Return true when a participant contains a SMARTS pattern."""
    mol = participant.get_mol()
    return pattern is not None and mol is not None and mol.HasSubstructMatch(pattern)
