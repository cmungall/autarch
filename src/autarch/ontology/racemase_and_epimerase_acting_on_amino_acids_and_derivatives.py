"""racemase and epimerase activity, acting on amino acids and derivatives.

Catalysis of a reaction that alters the configuration of one or more chiral
centers in an amino acid.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_DIPHOSPHATE,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
)
from autarch.ontology.racemase_and_epimerase import RacemaseAndEpimerase
from autarch.stereochemistry import are_stereoisomers


class RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives(RacemaseAndEpimerase):
    """racemase and epimerase activity, acting on amino acids and derivatives.

    Catalysis of a reaction that alters the configuration of one or more chiral
    centers in an amino acid.
    """

    GO_ID = "GO:0016855"
    EC_NUMBER_PREFIX = "5.1.1.-"
    EXCLUDED_CHEBIS = {
        CHEBI_H2O,
        CHEBI_O2,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_FAD,
        CHEBI_FADH2,
        CHEBI_ATP,
        CHEBI_ADP,
        CHEBI_CO2,
    }
    AMINO_ACID_DERIVATIVE_PATTERN = Chem.MolFromSmarts(
        "[N;X3,X4+;H0,H1,H2,H3+;!$(N=*);!$(N#*);!$(N[#6]=O)][C;X4;H0,H1]([#6,*])[C](=O)[O,N,*]"
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for amino-acid stereoinversion without external cofactors."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not amino-acid racemase chemistry",
            )

        atp_coupled_result = self._check_atp_dependent_racemase(reaction)
        if atp_coupled_result.is_member:
            return atp_coupled_result

        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        if chebis & self.EXCLUDED_CHEBIS:
            return ClassificationResult(
                is_member=False,
                explanation="External cofactors indicate a different reaction class",
            )

        left_candidates = [
            participant
            for participant in reaction.left_participants
            if self._is_amino_acid_derivative(participant)
        ]
        right_candidates = [
            participant
            for participant in reaction.right_participants
            if self._is_amino_acid_derivative(participant)
        ]
        if len(left_candidates) != 1 or len(right_candidates) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Requires one structured amino-acid-like participant on each side",
            )

        substrate = left_candidates[0]
        product = right_candidates[0]
        if not self._same_connectivity_ignore_stereo(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="Amino-acid racemization conserves molecular connectivity",
            )

        if not self._has_stereochemical_inversion(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="No stereochemical inversion detected for the amino-acid-like substrate",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Amino-acid racemase/epimerase: stereochemical inversion of an amino-acid-like scaffold",
        )

    def _check_atp_dependent_racemase(
        self,
        reaction: Reaction,
    ) -> ClassificationResult:
        """Detect ATP-hydrolysis-coupled amino-acid racemization."""
        left_ids = {
            participant.chebi_id
            for participant in reaction.left_participants
            if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id
            for participant in reaction.right_participants
            if participant.chebi_id
        }
        if not {CHEBI_ATP, CHEBI_H2O} <= left_ids or not {
            CHEBI_AMP,
            CHEBI_DIPHOSPHATE,
        } <= right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="No ATP-hydrolysis-coupled amino-acid racemase pattern",
            )

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_ATP, CHEBI_H2O}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id
            not in {CHEBI_AMP, CHEBI_DIPHOSPHATE, CHEBI_H_PLUS}
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent racemase requires one amino-acid substrate/product pair",
            )

        substrate = left_core[0]
        product = right_core[0]
        if not (
            self._is_amino_acid_derivative(substrate)
            and self._is_amino_acid_derivative(product)
        ):
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent racemase core is not amino-acid-like",
            )
        if not self._same_connectivity_ignore_stereo(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent amino-acid racemization conserves molecular connectivity",
            )
        if not self._has_stereochemical_inversion(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="No amino-acid stereochemical inversion detected in ATP-dependent racemase",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Amino-acid racemase/epimerase: ATP-hydrolysis-coupled stereochemical inversion of an amino-acid-like scaffold",
        )

    @classmethod
    def _is_amino_acid_derivative(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None:
            return False
        if not mol.HasSubstructMatch(cls.AMINO_ACID_DERIVATIVE_PATTERN):
            return False
        return bool(Chem.FindMolChiralCenters(mol, includeUnassigned=True))

    @staticmethod
    def _same_connectivity_ignore_stereo(left: Participant, right: Participant) -> bool:
        if left.inchi and right.inchi:
            return (
                left.inchi.split("/t")[0].split("/m")[0].split("/s")[0]
                == right.inchi.split("/t")[0].split("/m")[0].split("/s")[0]
            )
        left_mol = left.get_mol()
        right_mol = right.get_mol()
        if left_mol is None or right_mol is None:
            return False
        left_copy = Chem.Mol(left_mol)
        right_copy = Chem.Mol(right_mol)
        Chem.RemoveStereochemistry(left_copy)
        Chem.RemoveStereochemistry(right_copy)
        return Chem.MolToSmiles(left_copy, isomericSmiles=False) == Chem.MolToSmiles(
            right_copy, isomericSmiles=False
        )

    @staticmethod
    def _has_stereochemical_inversion(left: Participant, right: Participant) -> bool:
        if left.inchi and right.inchi:
            is_stereo, _ = are_stereoisomers(left.inchi, right.inchi)
            if is_stereo:
                return True
        left_mol = left.get_mol()
        right_mol = right.get_mol()
        if left_mol is None or right_mol is None:
            return False
        left_iso = Chem.MolToSmiles(left_mol, isomericSmiles=True)
        right_iso = Chem.MolToSmiles(right_mol, isomericSmiles=True)
        left_copy = Chem.Mol(left_mol)
        right_copy = Chem.Mol(right_mol)
        Chem.RemoveStereochemistry(left_copy)
        Chem.RemoveStereochemistry(right_copy)
        left_flat = Chem.MolToSmiles(left_copy, isomericSmiles=False)
        right_flat = Chem.MolToSmiles(right_copy, isomericSmiles=False)
        return left_flat == right_flat and left_iso != right_iso
