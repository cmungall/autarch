"""amino-acid racemase activity."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.racemase_and_epimerase_acting_on_amino_acids_and_derivatives import (
    RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives,
)


class AminoAcidRacemase(ExplicitGoAggregate):
    """amino-acid racemase activity."""

    GO_ID = "GO:0047661"
    CONCEPT_PHRASE = "amino-acid racemase activity"
    CHILD_CLASSES = (RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives,)
    FREE_ALPHA_AMINO_ACID_PATTERN = Chem.MolFromSmarts(
        "[N;X3,X4+;H0,H1,H2,H3+;!$(N=*);!$(N#*);!$(N[#6]=O)]"
        "[C;X4;H0,H1]([#6,*])[C](=O)[O;H0,H1,-]"
    )
    AMIDE_OR_LACTAM_PATTERN = Chem.MolFromSmarts("[C](=O)[N]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for free amino-acid racemase activity.

        The broader amino-acid derivative child includes peptide, protein-bound,
        lactam, and beta-lactam epimerases. This GO wrapper keeps the narrower
        free amino-acid racemase scope.
        """
        child_result = super().check_membership_impl(reaction)
        if not child_result.is_member:
            return child_result

        if self._has_polymer_residue(reaction):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Protein or polymer residue context is outside free "
                    "amino-acid racemase scope"
                ),
            )

        amino_acid_candidates = self._amino_acid_candidates(reaction)
        if not amino_acid_candidates:
            return ClassificationResult(
                is_member=False,
                explanation="No free alpha-amino-acid substrate/product pair found",
            )

        if not all(
            self._is_free_amino_acid_scope(candidate)
            for candidate in amino_acid_candidates
        ):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Peptide, lactam, or amide derivatization is outside free "
                    "amino-acid racemase scope"
                ),
            )

        return child_result

    @staticmethod
    def _has_polymer_residue(reaction: Reaction) -> bool:
        return any(
            participant.polymer_type is not None
            for participant in reaction.left_participants + reaction.right_participants
        )

    @staticmethod
    def _amino_acid_candidates(reaction: Reaction) -> list[Participant]:
        child = RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives
        return [
            participant
            for participant in reaction.left_participants + reaction.right_participants
            if child._is_amino_acid_derivative(participant)
        ]

    @classmethod
    def _is_free_amino_acid_scope(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None:
            return False
        return mol.HasSubstructMatch(
            cls.FREE_ALPHA_AMINO_ACID_PATTERN
        ) and not mol.HasSubstructMatch(cls.AMIDE_OR_LACTAM_PATTERN)
