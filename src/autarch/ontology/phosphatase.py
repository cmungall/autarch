"""Phosphatase reaction classification using pattern DSL.

Phosphatases are hydrolases that specifically remove phosphate groups.

History
-------

## 2025-12-22

Fixed phosphate ChEBI ID detection: RHEA uses CHEBI:16838 ("polyphosphate")
for orthophosphate products, not CHEBI:43474. Added correct ChEBI IDs.

## 2025-12-21

Refactored to use SMARTS-based phosphate detection (Moiety.PHOSPHATE) via
Participant.is_phosphorylated() instead of name-based matching for substrate
detection.
"""

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.hydrolase import Hydrolase
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)


TAUTOMER_ENUMERATOR = rdMolStandardize.TautomerEnumerator()


class Phosphatase(Hydrolase):
    """phosphatase

    Examples:
    - Protein phosphatases: phospho-protein + H2O → protein + phosphate
    - Glucose-6-phosphatase: glucose-6-P + H2O → glucose + Pi
    - Phosphomonoesterases that cleave C-O-P bonds and release phosphate
    """

    GO_ID = "GO:0016791"  # phosphatase activity
    EC_NUMBER_PREFIX = "3.1.3.-"
    PHOSPHOPROTEIN_RESIDUE_IDS = {
        "CHEBI:61978",  # O-phospho-L-tyrosine residue
        "CHEBI:83421",  # O-phospho-L-serine residue
        "CHEBI:64837",  # N(pros)-phospho-L-histidine residue
        "CHEBI:83586",  # N(tele)-phospho-L-histidine residue
        "CHEBI:83226",  # N(omega)-phospho-L-arginine residue
        "CHEBI:61977",  # O-phospho-L-threonine residue
    }
    PHOSPHATE_PRODUCT_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a phosphatase using pattern matching.

        Strategy:
        1. First check if it's a hydrolase (parent class)
        2. Must have water as reactant (hydrolysis requirement)
        3. Must produce free phosphate/diphosphate (not just transfer)
        4. Try pattern matching for specific phosphatase patterns
        5. Verify phosphorus-containing substrate on left side
        """
        exact_residue_result = self._check_exact_phosphoprotein_residue(
            reaction.left_participants,
            reaction.right_participants,
        )
        if exact_residue_result.is_member:
            return exact_residue_result

        reverse_exact_residue_result = self._check_exact_phosphoprotein_residue(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse_exact_residue_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    f"{reverse_exact_residue_result.explanation} "
                    "(reverse reaction orientation)"
                ),
            )

        phosphomonoester_result = self._check_structural_phosphomonoester_hydrolysis(
            reaction,
        )
        if phosphomonoester_result.is_member:
            return phosphomonoester_result

        return ClassificationResult(
            is_member=False,
            explanation="No exact residue or structural phosphomonoester hydrolysis evidence",
        )

    @classmethod
    def _check_exact_phosphoprotein_residue(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        """Recognize no-structure phosphoprotein residue dephosphorylation IDs."""
        has_water = any(
            participant.chebi_id == CHEBI_H2O for participant in left_participants
        )
        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="Exact phosphoprotein residue rule requires water",
            )

        has_phosphate_product = any(
            participant.chebi_id in cls.PHOSPHATE_PRODUCT_IDS
            for participant in right_participants
        )
        if not has_phosphate_product:
            return ClassificationResult(
                is_member=False,
                explanation="Exact phosphoprotein residue rule requires phosphate release",
            )

        has_phosphoprotein_residue = any(
            participant.chebi_id in cls.PHOSPHOPROTEIN_RESIDUE_IDS
            for participant in left_participants
        )
        if not has_phosphoprotein_residue:
            return ClassificationResult(
                is_member=False,
                explanation="No exact phosphoprotein residue substrate detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Phosphatase: exact phosphoprotein residue dephosphorylation",
        )

    @classmethod
    def _check_structural_phosphomonoester_hydrolysis(
        cls,
        reaction: Reaction,
    ) -> ClassificationResult:
        """Recognize single-substrate phosphomonoester hydrolysis."""
        if not any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Structural phosphomonoester rule requires water",
            )

        if not any(
            participant.chebi_id in cls.PHOSPHATE_PRODUCT_IDS
            for participant in reaction.right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Structural phosphomonoester rule requires phosphate release",
            )

        left_reactive = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
            if cls._is_informative_participant(participant)
        ]
        if len(left_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Structural phosphomonoester rule requires one substantive substrate",
            )

        ignored_product_ids = cls.PHOSPHATE_PRODUCT_IDS | {CHEBI_H_PLUS, CHEBI_H2O}
        right_reactive = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in ignored_product_ids
            if cls._is_informative_participant(participant)
        ]
        if len(right_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Structural phosphomonoester rule requires one dephosphorylated product",
            )

        left_count = cls._phosphomonoester_center_count(left_reactive)
        right_count = cls._phosphomonoester_center_count(right_reactive)
        if left_count == 0 or right_count >= left_count:
            return ClassificationResult(
                is_member=False,
                explanation="No phosphomonoester center is hydrolyzed",
            )

        right_product_key = cls._tautomer_insensitive_key(right_reactive[0])
        if right_product_key not in cls._dephosphorylated_product_keys(
            left_reactive[0],
        ):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Structural phosphomonoester rule requires the organic product "
                    "to match direct dephosphorylation of the substrate"
                ),
            )

        return ClassificationResult(
            is_member=True,
            explanation="Phosphatase: structural phosphomonoester hydrolysis with phosphate release",
        )

    @classmethod
    def _phosphomonoester_center_count(
        cls,
        participants: list[Participant],
    ) -> int:
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            center_count = 0
            for atom in mol.GetAtoms():
                if atom.GetAtomicNum() != 15:
                    continue
                oxygen_neighbors = sum(
                    1 for neighbor in atom.GetNeighbors() if neighbor.GetAtomicNum() == 8
                )
                if (
                    oxygen_neighbors >= 3
                    and cls._phosphate_organic_link_count(atom) == 1
                ):
                    center_count += 1
            total += center_count * max(participant.count, 1)
        return total

    @classmethod
    def _dephosphorylated_product_keys(cls, participant: Participant) -> set[str]:
        """Return tautomer-normalized products from removing one phosphate ester."""
        mol = participant.get_mol()
        if mol is None:
            return set()

        keys = set()
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() != 15:
                continue
            oxygen_neighbors = [
                neighbor for neighbor in atom.GetNeighbors() if neighbor.GetAtomicNum() == 8
            ]
            if len(oxygen_neighbors) < 3:
                continue

            linking_oxygens = [
                oxygen
                for oxygen in oxygen_neighbors
                if cls._is_phosphate_organic_link(atom, oxygen)
            ]
            if len(linking_oxygens) != 1:
                continue

            edited = Chem.RWMol(mol)
            remove_atom_indices = {
                atom.GetIdx(),
                *(
                    neighbor.GetIdx()
                    for neighbor in atom.GetNeighbors()
                    if neighbor.GetIdx() != linking_oxygens[0].GetIdx()
                ),
            }
            for atom_index in sorted(remove_atom_indices, reverse=True):
                edited.RemoveAtom(atom_index)

            key = cls._tautomer_insensitive_mol_key(edited.GetMol())
            if key is not None:
                keys.add(key)
        return keys

    @classmethod
    def _is_phosphate_organic_link(
        cls,
        phosphorus: Chem.Atom,
        oxygen: Chem.Atom,
    ) -> bool:
        """Return true when an O-P bond is the organic ester linkage."""
        return any(
            neighbor.GetIdx() != phosphorus.GetIdx()
            and (
                neighbor.GetAtomicNum() == 0
                or (
                    neighbor.GetAtomicNum() == 6
                    and not cls._is_carbonyl_carbon(neighbor)
                )
            )
            for neighbor in oxygen.GetNeighbors()
        )

    @classmethod
    def _tautomer_insensitive_key(cls, participant: Participant) -> str | None:
        """Return a canonical structure key ignoring stereochemistry and tautomer form."""
        mol = participant.get_mol()
        if mol is None:
            return None
        return cls._tautomer_insensitive_mol_key(mol)

    @staticmethod
    def _tautomer_insensitive_mol_key(mol: Chem.Mol) -> str:
        Chem.SanitizeMol(mol)
        tautomer = TAUTOMER_ENUMERATOR.Canonicalize(mol)
        return Chem.MolToSmiles(tautomer, canonical=True, isomericSmiles=False)

    @classmethod
    def _phosphate_organic_link_count(cls, phosphorus: Chem.Atom) -> int:
        links = 0
        for oxygen in phosphorus.GetNeighbors():
            if oxygen.GetAtomicNum() != 8:
                continue
            if cls._is_phosphate_organic_link(phosphorus, oxygen):
                links += 1
        return links

    @staticmethod
    def _is_carbonyl_carbon(atom: Chem.Atom) -> bool:
        if atom.GetAtomicNum() != 6:
            return False
        return any(
            bond.GetBondType() == Chem.BondType.DOUBLE
            and bond.GetOtherAtom(atom).GetAtomicNum() == 8
            for bond in atom.GetBonds()
        )

    @staticmethod
    def _is_informative_participant(participant: Participant) -> bool:
        return bool(
            participant.chebi_id
            or participant.smiles
            or participant.inchi
            or participant.polymer_type
            or participant.linkage
            or participant.monomer
        )
