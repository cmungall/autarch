"""nucleotide diphosphatase.

Catalysis of the reaction: a nucleoside triphosphate + H2O = the corresponding
nucleoside monophosphate + diphosphate + H(+).
"""

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_DIPHOSPHATE = "CHEBI:33019"


class NucleotideDiphosphatase(ReactionClass):
    """nucleotide diphosphatase.

    Catalysis of the reaction: a nucleoside triphosphate + H2O = the corresponding
    nucleoside monophosphate + diphosphate + H(+).
    """

    EC_NUMBER_PREFIX = "3.6.1.9"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    P_ANHYDRIDE_PATTERN = Chem.MolFromSmarts("[PX4][OX2][PX4]")
    RING_OXYGEN_PATTERN = Chem.MolFromSmarts("[O;R]")

    SUBSTRATE_TO_PRODUCT = {
        "CHEBI:61555": "CHEBI:246422",
        "CHEBI:30616": "CHEBI:456215",
        "CHEBI:61481": "CHEBI:57566",
        "CHEBI:61557": "CHEBI:58043",
        "CHEBI:37563": "CHEBI:60377",
        "CHEBI:61404": "CHEBI:58245",
        "CHEBI:61382": "CHEBI:61194",
        "CHEBI:61429": "CHEBI:57673",
        "CHEBI:37568": "CHEBI:63528",
        "CHEBI:61314": "CHEBI:57464",
        "CHEBI:37565": "CHEBI:58115",
        "CHEBI:46398": "CHEBI:57865",
        "CHEBI:61402": "CHEBI:58053",
    }

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = [participant.chebi_id for participant in reaction.left_participants if participant.chebi_id]
        right_ids = [participant.chebi_id for participant in reaction.right_participants if participant.chebi_id]

        if CHEBI_H2O not in left_ids:
            return ClassificationResult(is_member=False, explanation="Requires water as reactant")
        if CHEBI_DIPHOSPHATE not in right_ids:
            return ClassificationResult(is_member=False, explanation="Requires diphosphate product")

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id != CHEBI_H2O
            and (participant.chebi_id is not None or participant.smiles is not None)
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_DIPHOSPHATE, CHEBI_H_PLUS}
            and (participant.chebi_id is not None or participant.smiles is not None)
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(is_member=False, explanation="Expected one nucleotide substrate and one nucleotide monophosphate product")

        substrate = left_core[0]
        product = right_core[0]
        if substrate.chebi_id and product.chebi_id and self.SUBSTRATE_TO_PRODUCT.get(substrate.chebi_id) == product.chebi_id:
            return ClassificationResult(is_member=True, explanation="Nucleotide diphosphatase: hydrolysis of a nucleoside triphosphate to the corresponding monophosphate and diphosphate")

        if self._is_structural_nucleoside_triphosphate_to_monophosphate(substrate, product):
            return ClassificationResult(is_member=True, explanation="Nucleotide diphosphatase: structural nucleoside triphosphate to monophosphate hydrolysis with diphosphate release")

        if substrate.chebi_id and product.chebi_id and self.SUBSTRATE_TO_PRODUCT.get(substrate.chebi_id) != product.chebi_id:
            return ClassificationResult(is_member=False, explanation="Organic branch does not match a supported nucleotide diphosphatase pair")

        return ClassificationResult(is_member=False, explanation="No nucleoside triphosphate to monophosphate diphosphatase signature detected")

    @classmethod
    def _is_structural_nucleoside_triphosphate_to_monophosphate(
        cls,
        substrate: Participant,
        product: Participant,
    ) -> bool:
        if substrate.get_mol() is None or product.get_mol() is None:
            return False
        if cls._phosphorus_count(substrate) != 3 or cls._phosphorus_count(product) != 1:
            return False
        if not cls._has_p_anhydride(substrate) or cls._has_p_anhydride(product):
            return False
        if not cls._has_ring_oxygen(substrate):
            return False
        if cls._nitrogen_count(substrate) < 2:
            return False
        return cls._non_phosphorus_oxygen_scaffold_counts(
            substrate
        ) == cls._non_phosphorus_oxygen_scaffold_counts(product)

    @staticmethod
    def _phosphorus_count(participant: Participant) -> int:
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 15)

    @staticmethod
    def _nitrogen_count(participant: Participant) -> int:
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 7)

    @staticmethod
    def _non_phosphorus_oxygen_scaffold_counts(participant: Participant) -> Counter[int]:
        mol = participant.get_mol()
        if mol is None:
            return Counter()
        return Counter(
            atom.GetAtomicNum()
            for atom in mol.GetAtoms()
            if atom.GetAtomicNum() not in {1, 8, 15}
        )

    @classmethod
    def _has_p_anhydride(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        return mol is not None and cls.P_ANHYDRIDE_PATTERN is not None and mol.HasSubstructMatch(cls.P_ANHYDRIDE_PATTERN)

    @classmethod
    def _has_ring_oxygen(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        return mol is not None and cls.RING_OXYGEN_PATTERN is not None and mol.HasSubstructMatch(cls.RING_OXYGEN_PATTERN)
