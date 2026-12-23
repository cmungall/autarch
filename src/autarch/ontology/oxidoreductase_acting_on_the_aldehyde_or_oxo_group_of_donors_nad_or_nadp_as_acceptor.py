"""oxidoreductase acting on the aldehyde or oxo group of donors NAD or NADP as
acceptor.

Catalysis of an oxidation-reduction reaction in which the donor is an aldehyde
or oxo group and NAD or NADP is the acceptor.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, PolymerType, Reaction
from autarch.moiety import Moiety, is_aldehyde, is_carboxylic_acid, is_ketone
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.oxidoreductase import Oxidoreductase

CHEBI_POLYPHOSPHATE = "CHEBI:16838"


class OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor(
    Oxidoreductase
):
    """oxidoreductase acting on the aldehyde or oxo group of donors NAD or NADP
    as acceptor.

    Catalysis of an oxidation-reduction reaction in which the donor is an
    aldehyde or oxo group and NAD or NADP is the acceptor.
    """

    GO_ID = "GO:0016620"  # oxidoreductase activity, acting on the aldehyde or oxo group of donors, NAD or NADP as acceptor
    EC_NUMBER_PREFIX = "1.2.-.-"
    ACCEPTOR_OXIDIZED_CHEBIS = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
    ACCEPTOR_REDUCED_CHEBIS = {CHEBI_NADH, CHEBI_NADPH}
    SPECTATOR_CHEBIS = {
        CHEBI_H2O,
        CHEBI_H_PLUS,
        CHEBI_NAD_PLUS,
        CHEBI_NADP_PLUS,
        CHEBI_NADH,
        CHEBI_NADPH,
    }
    ATP_ACTIVATION_CHEBIS = {
        CHEBI_ATP,
        CHEBI_ADP,
        CHEBI_PHOSPHATE,
        CHEBI_POLYPHOSPHATE,
    }
    AMMONIA_CHEBIS = {CHEBI_NH3, CHEBI_NH4}
    FORMATE_PATTERN = Chem.MolFromSmarts("[CH1](=O)[O;H1,X1-]")
    CARBOXYLATE_PATTERN = Chem.MolFromSmarts(Moiety.CARBOXYL.value)
    ACYL_OXYGEN_ESTER_PATTERN = Chem.MolFromSmarts("[CX3](=O)[O;X2][C]")
    ACYL_PHOSPHATE_PATTERN = Chem.MolFromSmarts("[CX3](=O)O[P](=O)")
    S_HYDROXYMETHYL_PATTERN = Chem.MolFromSmarts("[S;X2][CH2][OX2H]")
    S_FORMYL_THIOESTER_PATTERN = Chem.MolFromSmarts("[C;H1](=O)[S;X2]")
    RING_OXYGEN_PATTERN = Chem.MolFromSmarts("[O;R]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for EC 1.2 oxidation signatures without relying on labels."""
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        has_acceptor_left = any(
            participant.chebi_id in self.ACCEPTOR_OXIDIZED_CHEBIS
            for participant in reaction.left_participants
        )
        has_reduced_acceptor_right = any(
            participant.chebi_id in self.ACCEPTOR_REDUCED_CHEBIS
            for participant in reaction.right_participants
        )
        has_forward_signature = has_acceptor_left and has_reduced_acceptor_right
        has_reduced_donor_left = any(
            participant.chebi_id in self.ACCEPTOR_REDUCED_CHEBIS
            for participant in reaction.left_participants
        )
        has_oxidized_acceptor_right = any(
            participant.chebi_id in self.ACCEPTOR_OXIDIZED_CHEBIS
            for participant in reaction.right_participants
        )
        has_reverse_signature = has_reduced_donor_left and has_oxidized_acceptor_right
        if not (has_forward_signature or has_reverse_signature):
            return ClassificationResult(
                is_member=False,
                explanation="No NAD(P)+ acceptor -> NAD(P)H reduction signature",
            )

        has_oxygen_cochemistry = any(
            participant.chebi_id in {CHEBI_O2, CHEBI_H2O2}
            for participant in reaction.all_participants()
        )
        if has_oxygen_cochemistry:
            return ClassificationResult(
                is_member=False,
                explanation="Oxygen/peroxide chemistry indicates a different oxidoreductase branch",
            )

        produces_ammonia = any(
            participant.chebi_id in self.AMMONIA_CHEBIS
            for participant in reaction.right_participants
        )
        if produces_ammonia:
            return ClassificationResult(
                is_member=False,
                explanation="Ammonia-releasing redox chemistry belongs to CH-NH2 donor classes",
            )

        left_non_spectators = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id
            not in self.SPECTATOR_CHEBIS | self.ATP_ACTIVATION_CHEBIS
        ]
        right_non_spectators = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id
            not in self.SPECTATOR_CHEBIS | self.ATP_ACTIVATION_CHEBIS
        ]
        if not left_non_spectators or not right_non_spectators:
            return ClassificationResult(
                is_member=False,
                explanation="No non-cofactor substrate/product pair to evaluate",
            )

        if has_reverse_signature:
            if self._has_reverse_atp_semialdehyde_reduction(
                reaction,
                left_non_spectators,
                right_non_spectators,
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        "Aldehyde/oxo oxidoreductase: reverse-direction "
                        "ATP/NAD(P)H carboxylate reduction to an aldehyde"
                    ),
                )
            return ClassificationResult(
                is_member=False,
                explanation="No reverse-direction aldehyde/oxo redox signature detected",
            )

        if self._has_s_hydroxymethyl_glycoside_to_s_formyl_thioester(
            left_non_spectators,
            right_non_spectators,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Aldehyde/oxo oxidoreductase: NAD(P)+-dependent oxidation "
                    "of a glycoside-like S-hydroxymethyl aldehyde adduct to an S-formyl thioester"
                ),
            )

        has_oxo_donor = any(
            self._is_oxo_donor(participant) for participant in left_non_spectators
        )
        if not has_oxo_donor:
            return ClassificationResult(
                is_member=False,
                explanation="No aldehyde or oxo donor detected on the substrate side",
            )
        has_aldehyde_or_formate_donor = any(
            self._is_aldehyde_or_formate_donor(participant)
            for participant in left_non_spectators
        )

        has_carboxylate_product = any(
            self._is_carboxylate_product(participant)
            for participant in right_non_spectators
        )
        carboxylate_count_increases = self._carboxylate_count(
            right_non_spectators
        ) > self._carboxylate_count(left_non_spectators)
        has_thioester_product = any(
            participant.is_thioester() for participant in right_non_spectators
        )
        has_acyl_oxygen_ester_product = any(
            self._is_acyl_oxygen_ester_product(participant)
            for participant in right_non_spectators
        )
        has_acyl_phosphate_product = any(
            self._is_acyl_phosphate_product(participant)
            for participant in right_non_spectators
        )
        has_co2_product = any(
            participant.chebi_id == CHEBI_CO2 for participant in right_non_spectators
        )

        if (
            (
                has_carboxylate_product
                and has_aldehyde_or_formate_donor
                and carboxylate_count_increases
            )
            or (has_acyl_oxygen_ester_product and has_aldehyde_or_formate_donor)
            or has_thioester_product
            or has_acyl_phosphate_product
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Aldehyde/oxo oxidoreductase: NAD(P)+-dependent oxidation to carboxylate, acyl phosphate, or thioester",
            )

        if (
            any(
                self._is_formate_like(participant)
                for participant in left_non_spectators
            )
            and has_co2_product
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Aldehyde/oxo oxidoreductase: formate-like donor oxidized to CO2 with NAD(P)+ acceptor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No oxidized product consistent with aldehyde/oxo donor chemistry",
        )

    @classmethod
    def _is_oxo_donor(cls, participant: Participant) -> bool:
        if not participant.smiles:
            return False
        if cls._is_aldehyde_or_formate_donor(participant):
            return True
        if not is_ketone(participant.smiles, participant.chebi_id):
            return False
        if participant.has_moiety(Moiety.HYDROXYL):
            return False
        return bool(
            is_carboxylic_acid(participant.smiles, participant.chebi_id)
            or participant.is_phosphorylated()
            or participant.is_thioester()
        )

    @classmethod
    def _is_aldehyde_or_formate_donor(cls, participant: Participant) -> bool:
        """Check for donors whose oxidation directly yields carboxylate/CO2."""
        return bool(
            participant.smiles
            and (
                is_aldehyde(participant.smiles, participant.chebi_id)
                or cls._is_formate_like(participant)
            )
        )

    @staticmethod
    def _is_carboxylate_product(participant: Participant) -> bool:
        return bool(
            participant.smiles
            and is_carboxylic_acid(participant.smiles, participant.chebi_id)
        )

    @classmethod
    def _has_reverse_atp_semialdehyde_reduction(
        cls,
        reaction: Reaction,
        left_non_spectators: list[Participant],
        right_non_spectators: list[Participant],
    ) -> bool:
        """Recognize ATP-coupled NAD(P)H reduction of a carboxylate to aldehyde."""
        has_atp_activation = (
            any(
                participant.chebi_id == CHEBI_ATP
                for participant in reaction.left_participants
            )
            and any(
                participant.chebi_id == CHEBI_ADP
                for participant in reaction.right_participants
            )
            and any(
                participant.chebi_id in {CHEBI_PHOSPHATE, CHEBI_POLYPHOSPHATE}
                for participant in reaction.right_participants
            )
        )
        return (
            has_atp_activation
            and cls._carboxylate_count(left_non_spectators)
            > cls._carboxylate_count(right_non_spectators)
            and any(
                cls._is_aldehyde_product(participant)
                for participant in right_non_spectators
            )
        )

    @staticmethod
    def _is_aldehyde_product(participant: Participant) -> bool:
        return bool(
            participant.smiles and is_aldehyde(participant.smiles, participant.chebi_id)
        )

    @classmethod
    def _has_s_hydroxymethyl_glycoside_to_s_formyl_thioester(
        cls,
        left_non_spectators: list[Participant],
        right_non_spectators: list[Participant],
    ) -> bool:
        """Recognize glycoside-linked formaldehyde-thiol adduct oxidation."""
        return any(
            cls._has_pattern(participant, cls.S_HYDROXYMETHYL_PATTERN)
            and cls._pattern_count(participant, cls.RING_OXYGEN_PATTERN) > 0
            for participant in left_non_spectators
        ) and any(
            cls._has_pattern(participant, cls.S_FORMYL_THIOESTER_PATTERN)
            and cls._pattern_count(participant, cls.RING_OXYGEN_PATTERN) > 0
            for participant in right_non_spectators
        )

    @staticmethod
    def _has_pattern(participant: Participant, pattern: Chem.Mol | None) -> bool:
        if pattern is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(pattern)

    @staticmethod
    def _pattern_count(participant: Participant, pattern: Chem.Mol | None) -> int:
        if pattern is None:
            return 0
        mol = participant.get_mol()
        if mol is None:
            return 0
        return len(mol.GetSubstructMatches(pattern))

    @classmethod
    def _carboxylate_count(cls, participants: list[Participant]) -> int:
        """Count carboxylate groups across substantive participants."""
        if cls.CARBOXYLATE_PATTERN is None:
            return 0
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += len(mol.GetSubstructMatches(cls.CARBOXYLATE_PATTERN))
        return total

    @classmethod
    def _is_formate_like(cls, participant: Participant) -> bool:
        if not participant.smiles or cls.FORMATE_PATTERN is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(cls.FORMATE_PATTERN)

    @classmethod
    def _is_acyl_oxygen_ester_product(cls, participant: Participant) -> bool:
        if (
            participant.polymer_type != PolymerType.TRNA
            or not participant.smiles
            or cls.ACYL_OXYGEN_ESTER_PATTERN is None
        ):
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(cls.ACYL_OXYGEN_ESTER_PATTERN)

    @classmethod
    def _is_acyl_phosphate_product(cls, participant: Participant) -> bool:
        if not participant.smiles or cls.ACYL_PHOSPHATE_PATTERN is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(cls.ACYL_PHOSPHATE_PATTERN)
