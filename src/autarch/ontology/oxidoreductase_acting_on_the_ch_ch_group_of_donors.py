"""CH-CH Oxidoreductase - EC 1.3 intermediate class.

EC 1.3: Oxidoreductases acting on the CH-CH group of donors.
These enzymes catalyze saturation/desaturation of C-C bonds.

This is the parent class for:
- EnoylReductase (EC 1.3.1): NAD/NADP as acceptor
- Desaturase (EC 1.3.8): FAD as acceptor

Pattern: R-CH=CH-R' + acceptor-H2 → R-CH2-CH2-R' + acceptor
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_FMN,
    CHEBI_O2,
)
from autarch.moiety import Moiety, is_aldehyde
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors_iron_sulfur_protein_as_acceptor import (
    OxidoreductaseActingOnTheCHCHGroupOfDonorsIronSulfurProteinAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheCHCHGroupOfDonorsOxygenAsAcceptor,
)

CHEBI_FADH2_ALT = "CHEBI:58307"
CHEBI_FUMARATE = "CHEBI:29806"
CHEBI_FUMARATE_ALT = "CHEBI:18012"
CHEBI_SUCCINATE = "CHEBI:30031"
CHEBI_SUCCINATE_ALT = "CHEBI:15741"


class OxidoreductaseActingOnTheCHCHGroupOfDonors(Oxidoreductase):
    """oxidoreductase acting on the CH-CH group of donors

    These enzymes catalyze:
    - Desaturation: R-CH2-CH2-R' → R-CH=CH-R' (single to double bond)
    - Saturation: R-CH=CH-R' → R-CH2-CH2-R' (double to single bond)

    Key distinction from other oxidoreductase subclasses:
    - EC 1.1: CH-OH group (alcohol oxidation/reduction)
    - EC 1.2: Aldehyde/oxo group
    - EC 1.3: CH-CH group (C=C bond interconversion) ← THIS CLASS
    - EC 1.4: CH-NH2 group (amino group)

    Characteristic patterns:
    - Enoyl-CoA/acyl-CoA interconversion (fatty acid metabolism)
    - Dihydro-compounds to aromatic/unsaturated (dihydroorotate → orotate)
    - Saturated → unsaturated naming patterns
    """

    GO_ID = "GO:0016627"  # oxidoreductase activity, acting on the CH-CH group of donors
    EC_NUMBER_PREFIX = "1.3.-.-"
    KETONE_PATTERN = Chem.MolFromSmarts("[#6][CX3](=O)[#6]")
    ACYL_PATTERN = Chem.MolFromSmarts("[CX3](=O)[O,S]")
    FUMARATE_IDS = {CHEBI_FUMARATE, CHEBI_FUMARATE_ALT}
    SUCCINATE_IDS = {CHEBI_SUCCINATE, CHEBI_SUCCINATE_ALT}
    SPECTATOR_IDS = {
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_FAD,
        CHEBI_FADH2,
        CHEBI_FADH2_ALT,
        CHEBI_FMN,
        CHEBI_H2O,
        CHEBI_H2O2,
        CHEBI_H_PLUS,
        CHEBI_O2,
    }

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction acts on CH-CH group.

        Strategy:
        1. Must be an oxidoreductase (parent)
        2. Require NAD(P)/flavin redox cofactor conversion
        3. Detect CH-CH chemistry structurally:
           - change in unsaturated C-C bond count across substrate/product sides
           - label-backed hydrogenation-state change for generic structures
        4. Exclude pure CH-OH (alcohol <-> carbonyl) signatures without CH-CH evidence
        """
        iron_sulfur_result = OxidoreductaseActingOnTheCHCHGroupOfDonorsIronSulfurProteinAsAcceptor().check_membership(
            reaction
        )
        if iron_sulfur_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-CH oxidoreductase: matched iron-sulfur acceptor child; "
                    f"{iron_sulfur_result.explanation}"
                ),
            )

        oxygen_acceptor_result = OxidoreductaseActingOnTheCHCHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction
        )
        if oxygen_acceptor_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-CH oxidoreductase: matched oxygen acceptor child; "
                    f"{oxygen_acceptor_result.explanation}"
                ),
            )

        if self._has_fumarate_succinate_chch_acceptor(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-CH oxidoreductase: fumarate/succinate acceptor pair "
                    "with donor C-C unsaturation change"
                ),
            )

        # First check if it's an oxidoreductase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        # Must use NAD+/NADP+ or flavin-family acceptor systems.
        nad_system = {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH}
        fad_system = {CHEBI_FAD, CHEBI_FADH2, CHEBI_FADH2_ALT, CHEBI_FMN}
        redox_cofactors = nad_system | fad_system

        has_redox_system = any(
            p.chebi_id in redox_cofactors
            for p in reaction.left_participants + reaction.right_participants
        )

        if not has_redox_system:
            return ClassificationResult(
                is_member=False,
                explanation="No NAD/NADP/FAD system - EC 1.3 parent requires a visible redox acceptor",
            )

        has_nad_pair = self._has_redox_pair(
            reaction.left_participants,
            reaction.right_participants,
            {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS},
            {CHEBI_NADH, CHEBI_NADPH},
        )
        has_fad_pair = self._has_redox_pair(
            reaction.left_participants,
            reaction.right_participants,
            {CHEBI_FAD, CHEBI_FMN},
            {CHEBI_FADH2, CHEBI_FADH2_ALT},
        )
        if not (has_nad_pair or has_fad_pair):
            return ClassificationResult(
                is_member=False,
                explanation="No NAD/NADP/FAD redox cofactor conversion detected",
            )

        label_lower = reaction.label.lower() if reaction.label else ""
        if self._has_condensation_or_methylation_context(label_lower):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Condensation or methylation context is not a direct "
                    "CH-CH donor oxidoreduction"
                ),
            )

        # Exclude oxygenase-like coupled chemistry:
        # O2 + reduced redox cofactor -> H2O/H2O2 is typically oxygenase/monooxygenase.
        has_o2_left = any(p.chebi_id == CHEBI_O2 for p in reaction.left_participants)
        has_reduced_left = any(
            p.chebi_id in {CHEBI_NADH, CHEBI_NADPH, CHEBI_FADH2}
            for p in reaction.left_participants
        )
        has_oxidized_right = any(
            p.chebi_id in {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS, CHEBI_FAD}
            for p in reaction.right_participants
        )
        has_oxygen_reduction_products = any(
            p.chebi_id in {CHEBI_H2O, CHEBI_H2O2} for p in reaction.right_participants
        )
        if (
            has_o2_left
            and has_reduced_left
            and (has_oxidized_right or has_oxygen_reduction_products)
        ):
            return ClassificationResult(
                is_member=False,
                explanation="O2-coupled oxygenase signature - not CH-CH donor oxidoreductase",
            )

        left_non_spectators = [
            p
            for p in reaction.left_participants
            if p.chebi_id not in self.SPECTATOR_IDS
        ]
        right_non_spectators = [
            p
            for p in reaction.right_participants
            if p.chebi_id not in self.SPECTATOR_IDS
        ]

        if not left_non_spectators or not right_non_spectators:
            return ClassificationResult(
                is_member=False,
                explanation="No substantive donor/product pair detected",
            )

        # Structural CH-CH evidence:
        # 1) net change in unsaturated C-C bond counts across sides, including
        #    aromatic C-C bonds for dihydro-to-aromatic oxidations, or
        # 2) label-backed hydrogenation-state changes for generic structures.
        left_cc_double_bonds = self._count_cc_double_bonds(left_non_spectators)
        right_cc_double_bonds = self._count_cc_double_bonds(right_non_spectators)
        has_cc_interconversion = left_cc_double_bonds != right_cc_double_bonds
        has_hydrogenation_label = self._has_hydrogenation_state_label(reaction)

        if not (has_cc_interconversion or has_hydrogenation_label):
            return ClassificationResult(
                is_member=False,
                explanation="No structural CH-CH interconversion signature detected",
            )

        if self._has_aldehyde_to_acyl_redox(left_non_spectators, right_non_spectators):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Aldehyde/acyl redox signature indicates EC 1.2 chemistry, "
                    "not CH-CH donor oxidation"
                ),
            )

        # CH-OH exclusion: if the non-spectator conversion is purely alcohol<->carbonyl
        # and we lack independent CH-CH evidence, route to EC 1.1.
        has_alcohol_left = any(self._is_alcohol_like(p) for p in left_non_spectators)
        has_alcohol_right = any(self._is_alcohol_like(p) for p in right_non_spectators)
        has_carbonyl_left = any(self._is_carbonyl_like(p) for p in left_non_spectators)
        has_carbonyl_right = any(
            self._is_carbonyl_like(p) for p in right_non_spectators
        )
        has_choh_oxidoreduction = (has_alcohol_left and has_carbonyl_right) or (
            has_carbonyl_left and has_alcohol_right
        )
        if has_choh_oxidoreduction and not has_cc_interconversion:
            return ClassificationResult(
                is_member=False,
                explanation="Alcohol/carbonyl redox without CH-CH bond change - EC 1.1, not EC 1.3",
            )

        # Determine acceptor type
        has_fad = any(
            p.chebi_id in fad_system
            for p in reaction.left_participants + reaction.right_participants
        )

        acceptor = "FAD" if has_fad else "NAD(P)+"

        return ClassificationResult(
            is_member=True,
            explanation=f"CH-CH oxidoreductase: {acceptor}-dependent saturation/desaturation",
        )

    @staticmethod
    def _has_redox_pair(
        left_participants: list[Participant],
        right_participants: list[Participant],
        oxidized_chebis: set[str],
        reduced_chebis: set[str],
    ) -> bool:
        """Detect oxidized/reduced cofactor conversion in either orientation."""
        left_ids = {participant.chebi_id for participant in left_participants}
        right_ids = {participant.chebi_id for participant in right_participants}
        forward = bool(left_ids & oxidized_chebis) and bool(right_ids & reduced_chebis)
        reverse = bool(left_ids & reduced_chebis) and bool(right_ids & oxidized_chebis)
        return forward or reverse

    @classmethod
    def _has_fumarate_succinate_chch_acceptor(cls, reaction: Reaction) -> bool:
        """Detect fumarate/succinate as a non-nicotinamide CH-CH acceptor pair."""
        left_ids = {participant.chebi_id for participant in reaction.left_participants}
        right_ids = {
            participant.chebi_id for participant in reaction.right_participants
        }
        has_pair = (
            bool(left_ids & cls.FUMARATE_IDS) and bool(right_ids & cls.SUCCINATE_IDS)
        ) or (bool(left_ids & cls.SUCCINATE_IDS) and bool(right_ids & cls.FUMARATE_IDS))
        if not has_pair:
            return False

        acceptor_ids = cls.FUMARATE_IDS | cls.SUCCINATE_IDS
        left_core = cls._organic_core_participants(
            reaction.left_participants,
            cls.SPECTATOR_IDS | acceptor_ids,
        )
        right_core = cls._organic_core_participants(
            reaction.right_participants,
            cls.SPECTATOR_IDS | acceptor_ids,
        )
        if len(left_core) != 1 or len(right_core) != 1:
            return False

        return cls._count_cc_double_bonds(left_core) != cls._count_cc_double_bonds(
            right_core
        ) or cls._has_hydrogenation_state_label(reaction)

    @staticmethod
    def _organic_core_participants(
        participants: list[Participant],
        excluded_chebis: set[str],
    ) -> list[Participant]:
        """Return carbon-containing participants after removing cofactors."""
        core: list[Participant] = []
        for participant in participants:
            if participant.chebi_id in excluded_chebis:
                continue
            mol = participant.get_mol()
            if mol is None:
                continue
            if any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
                core.append(participant)
        return core

    @staticmethod
    def _has_condensation_or_methylation_context(label_lower: str) -> bool:
        """Reject multi-step construction contexts adjacent to CH-CH redox."""
        has_malonyl_condensation = (
            ("malonyl-coa" in label_lower or "methylmalonyl-coa" in label_lower)
            and " co2" in label_lower
            and " coa" in label_lower
        )
        has_sam_methylation = (
            "s-adenosyl-l-methionine" in label_lower
            and "s-adenosyl-l-homocysteine" in label_lower
        )
        return has_malonyl_condensation or has_sam_methylation

    @classmethod
    def _count_cc_double_bonds(cls, participants: list[Participant]) -> int:
        """Count unsaturated carbon-carbon bonds across participants."""
        count = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            for bond in mol.GetBonds():
                if (
                    bond.GetBeginAtom().GetAtomicNum() == 6
                    and bond.GetEndAtom().GetAtomicNum() == 6
                ):
                    if (
                        bond.GetBondType() == Chem.BondType.DOUBLE
                        or bond.GetIsAromatic()
                    ):
                        count += max(participant.count, 1)
        return count

    @staticmethod
    def _has_hydrogenation_state_label(reaction: Reaction) -> bool:
        """Detect named dihydro/dehydro interconversions for generic structures."""
        label = reaction.label.lower() if reaction.label else ""
        if "=" not in label:
            return False
        left_label, right_label = label.split("=", maxsplit=1)
        left_reduced = OxidoreductaseActingOnTheCHCHGroupOfDonors._has_reduced_label(
            left_label
        )
        right_reduced = OxidoreductaseActingOnTheCHCHGroupOfDonors._has_reduced_label(
            right_label
        )
        left_dehydro = "dehydro" in left_label
        right_dehydro = "dehydro" in right_label
        return left_reduced != right_reduced or left_dehydro != right_dehydro

    @staticmethod
    def _has_reduced_label(label_part: str) -> bool:
        """Return true for dihydro/tetrahydro names, excluding dihydroxy."""
        hydrogenation_markers = ("dihydro", "tetrahydro", "hexahydro")
        return any(
            marker in label_part and f"{marker}xy" not in label_part
            for marker in hydrogenation_markers
        )

    @classmethod
    def _has_aldehyde_to_acyl_redox(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect aldehyde oxidation to carboxylate, ester, or thioester products."""
        left_aldehyde = any(cls._is_aldehyde_like(p) for p in left_participants)
        right_aldehyde = any(cls._is_aldehyde_like(p) for p in right_participants)
        left_acyl = any(cls._is_acyl_like(p) for p in left_participants)
        right_acyl = any(cls._is_acyl_like(p) for p in right_participants)
        return (left_aldehyde and right_acyl) or (right_aldehyde and left_acyl)

    @staticmethod
    def _is_aldehyde_like(participant: Participant) -> bool:
        return bool(
            participant.smiles and is_aldehyde(participant.smiles, participant.chebi_id)
        )

    @classmethod
    def _is_acyl_like(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None or cls.ACYL_PATTERN is None:
            return False
        return mol.HasSubstructMatch(cls.ACYL_PATTERN)

    @classmethod
    def _is_alcohol_like(cls, participant: Participant) -> bool:
        return participant.has_moiety(Moiety.HYDROXYL)

    @classmethod
    def _is_carbonyl_like(cls, participant: Participant) -> bool:
        if not participant.smiles:
            return False
        if is_aldehyde(participant.smiles, participant.chebi_id):
            return True
        mol = participant.get_mol()
        if mol is None:
            return False
        return cls.KETONE_PATTERN is not None and mol.HasSubstructMatch(
            cls.KETONE_PATTERN
        )
