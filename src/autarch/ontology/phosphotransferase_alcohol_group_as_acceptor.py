"""phosphotransferase activity, alcohol group as acceptor.

Catalysis of the transfer of a phosphorus-containing group from one compound
(donor) to an alcohol group (acceptor).
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import Moiety
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UTP,
)
from autarch.ontology.protein_kinase_activity import (
    has_generic_protein_phosphorylation_pair,
    has_protein_residue_phosphorylation_pair,
)
from autarch.ontology.transferase import Transferase

PROTEIN_ALCOHOL_RESIDUE_PHOSPHORYLATION_PAIRS = (
    ("CHEBI:29999", "CHEBI:83421"),  # L-seryl-[protein]
    ("CHEBI:30013", "CHEBI:61977"),  # L-threonyl-[protein]
    ("CHEBI:46858", "CHEBI:61978"),  # L-tyrosyl-[protein]
)
FREE_PHOSPHATE_PRODUCTS = {CHEBI_PHOSPHATE, "CHEBI:16838"}
ORGANIC_PHOSPHODONOR_BYPRODUCT_PAIRS = (
    (
        {"CHEBI:58702"},  # phosphoenolpyruvate
        {"CHEBI:15361"},  # pyruvate
    ),
    (
        {"CHEBI:58601", "CHEBI:57629"},  # alpha-D- and D-glucose 1-phosphate
        {"CHEBI:4167"},  # D-glucopyranose
    ),
    (
        {"CHEBI:57597"},  # sn-glycerol 3-phosphate
        {"CHEBI:17522"},  # glycerol
    ),
    (
        {"CHEBI:57604"},  # 3-phosphonato-D-glyceroyl phosphate
        {"CHEBI:58272"},  # 3-phosphonato-D-glycerate
    ),
)
CHEBI_HISTIDYL_PROTEIN = "CHEBI:29979"
CHEBI_PHOSPHOHISTIDYL_PROTEIN = "CHEBI:64837"


class PhosphotransferaseAlcoholGroupAsAcceptor(Transferase):
    """phosphotransferase activity, alcohol group as acceptor.

    Catalysis of the transfer of a phosphorus-containing group from one
    compound (donor) to an alcohol group (acceptor).
    """

    GO_ID = "GO:0016773"
    EC_NUMBER_PREFIX = "2.7.1.-"
    COFACTOR_CHEBIS = {
        CHEBI_ATP,
        CHEBI_ADP,
        CHEBI_AMP,
        CHEBI_GTP,
        CHEBI_GDP,
        CHEBI_CTP,
        CHEBI_CDP,
        CHEBI_UTP,
        CHEBI_UDP,
        CHEBI_H2O,
        CHEBI_H_PLUS,
        CHEBI_DIPHOSPHATE,
        *FREE_PHOSPHATE_PRODUCTS,
    }
    DONOR_PRODUCT_PAIRS = (
        (CHEBI_ATP, CHEBI_ADP),
        (CHEBI_ADP, CHEBI_AMP),
        (CHEBI_GTP, CHEBI_GDP),
        (CHEBI_CTP, CHEBI_CDP),
        (CHEBI_UTP, CHEBI_UDP),
        (CHEBI_DIPHOSPHATE, "CHEBI:16838"),
        (CHEBI_DIPHOSPHATE, CHEBI_PHOSPHATE),
    )
    PHOSPHORIC_ANHYDRIDE_PATTERN = Chem.MolFromSmarts("[P][O][P]")
    ACYL_PHOSPHATE_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])O[P]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for phosphoryl transfer onto an alcohol-bearing acceptor."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not alcohol-group phosphotransferase chemistry",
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

        return forward

    def _check_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        """Check one phosphoryl-transfer orientation."""
        if self._has_phosphohistidine_pts_alcohol_transfer(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Alcohol-group phosphotransferase: phosphohistidyl protein "
                    "donates phosphate to a sugar alcohol during PTS import"
                ),
            )

        donor_excluded_ids = self._recognized_donor_byproduct_excluded_ids(left, right)
        if donor_excluded_ids is None:
            return ClassificationResult(
                is_member=False,
                explanation="No nucleotide phosphate-donor -> nucleotide-product coupling pattern",
            )

        if self._has_self_transfer_from_organic_phosphodonor(
            left, right, donor_excluded_ids
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Alcohol-group phosphotransferase: organic phosphodonor self-transfer onto an alcohol acceptor",
            )

        cofactor_chebis = self.COFACTOR_CHEBIS | donor_excluded_ids
        left_core = [
            participant
            for participant in left
            if participant.chebi_id not in cofactor_chebis
        ]
        right_core = [
            participant
            for participant in right
            if participant.chebi_id not in cofactor_chebis
        ]
        if not left_core or not right_core:
            return ClassificationResult(
                is_member=False,
                explanation="No non-cofactor substrates/products to evaluate",
            )

        if self._has_protein_alcohol_phosphorylation_pair(left, right):
            return ClassificationResult(
                is_member=True,
                explanation="Alcohol-group phosphotransferase: ATP-dependent protein serine/threonine/tyrosine phosphorylation",
            )

        has_alcohol_acceptor = any(
            self._is_alcohol_acceptor(participant) for participant in left_core
        )
        if not has_alcohol_acceptor:
            return ClassificationResult(
                is_member=False,
                explanation="No alcohol-bearing acceptor detected on the substrate side",
            )

        if self._has_free_phosphate_activation_product(left, right):
            return ClassificationResult(
                is_member=False,
                explanation="Free phosphate release indicates activation chemistry rather than direct alcohol-group phosphorylation",
            )

        left_anhydrides = sum(
            self._phosphoric_anhydride_count(participant) for participant in left_core
        )
        right_anhydrides = sum(
            self._phosphoric_anhydride_count(participant) for participant in right_core
        )
        if right_anhydrides > left_anhydrides:
            return ClassificationResult(
                is_member=False,
                explanation="Formation of a new phosphoric anhydride indicates phosphate-group acceptor chemistry, not alcohol-group phosphorylation",
            )

        if any(self._is_acyl_phosphate(participant) for participant in right_core):
            return ClassificationResult(
                is_member=False,
                explanation="Acyl-phosphate formation indicates carboxyl-group acceptor chemistry, not alcohol-group phosphorylation",
            )

        left_total_phosphorus = sum(
            self._phosphorus_count(participant) for participant in left_core
        )
        right_total_phosphorus = sum(
            self._phosphorus_count(participant) for participant in right_core
        )
        has_phosphorylated_product = any(
            self._phosphorus_count(participant) > 0 for participant in right_core
        )
        if (
            not has_phosphorylated_product
            or right_total_phosphorus <= left_total_phosphorus
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No newly phosphorylated product detected outside the nucleotide cofactors",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Alcohol-group phosphotransferase: nucleotide-dependent phosphorylation of an alcohol acceptor",
        )

    @classmethod
    def _recognized_donor_byproduct_excluded_ids(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> set[str] | None:
        left_ids = {
            participant.chebi_id for participant in left if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id for participant in right if participant.chebi_id
        }

        for donor, product in cls.DONOR_PRODUCT_PAIRS:
            if donor in left_ids and product in right_ids:
                return set()

        for donor_ids, byproduct_ids in ORGANIC_PHOSPHODONOR_BYPRODUCT_PAIRS:
            if left_ids & donor_ids and right_ids & byproduct_ids:
                return donor_ids | byproduct_ids

        return None

    @classmethod
    def _has_self_transfer_from_organic_phosphodonor(
        cls,
        left: list[Participant],
        right: list[Participant],
        donor_excluded_ids: set[str],
    ) -> bool:
        """Detect two organic donor molecules where one phosphorylates the other."""
        if not donor_excluded_ids:
            return False

        donor_participants = [
            participant
            for participant in left
            if participant.chebi_id in donor_excluded_ids
        ]
        byproduct_participants = [
            participant
            for participant in right
            if participant.chebi_id in donor_excluded_ids
        ]
        if len(donor_participants) != 2 or len(byproduct_participants) != 1:
            return False
        if not any(
            cls._is_alcohol_acceptor(participant) for participant in donor_participants
        ):
            return False

        right_core = [
            participant
            for participant in right
            if participant.chebi_id not in {CHEBI_H_PLUS, *donor_excluded_ids}
        ]
        if len(right_core) != 1:
            return False

        donor_phosphorus = cls._phosphorus_count(donor_participants[0])
        return cls._phosphorus_count(right_core[0]) == donor_phosphorus + 1

    @staticmethod
    def _has_protein_alcohol_phosphorylation_pair(
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect generic or Ser/Thr/Tyr protein phosphorylation products."""
        left_ids = {
            participant.chebi_id for participant in left if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id for participant in right if participant.chebi_id
        }
        return has_generic_protein_phosphorylation_pair(
            left_ids,
            right_ids,
        ) or has_protein_residue_phosphorylation_pair(
            left_ids,
            right_ids,
            PROTEIN_ALCOHOL_RESIDUE_PHOSPHORYLATION_PAIRS,
        )

    @staticmethod
    def _has_phosphohistidine_pts_alcohol_transfer(
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect PTS transfer from phosphohistidine to a sugar alcohol."""
        left_ids = {
            participant.chebi_id for participant in left if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id for participant in right if participant.chebi_id
        }
        if (
            CHEBI_PHOSPHOHISTIDYL_PROTEIN not in left_ids
            or CHEBI_HISTIDYL_PROTEIN not in right_ids
        ):
            return False

        acceptors = [
            participant
            for participant in left
            if participant.chebi_id
            not in {CHEBI_PHOSPHOHISTIDYL_PROTEIN, CHEBI_H2O, CHEBI_H_PLUS}
            and participant.polymer_type != "protein"
        ]
        if not acceptors:
            return False

        return any(
            participant.chebi_id
            not in {
                CHEBI_HISTIDYL_PROTEIN,
                *FREE_PHOSPHATE_PRODUCTS,
            }
            and participant.polymer_type != "protein"
            and "phosphate" in (participant.name or "").lower()
            for participant in right
        )

    @classmethod
    def _has_free_phosphate_activation_product(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Reject free phosphate unless it is the byproduct of a PPi donor."""
        has_free_phosphate_product = any(
            participant.chebi_id in FREE_PHOSPHATE_PRODUCTS for participant in right
        )
        if not has_free_phosphate_product:
            return False
        has_diphosphate_donor = any(
            participant.chebi_id == CHEBI_DIPHOSPHATE for participant in left
        )
        return not has_diphosphate_donor

    @staticmethod
    def _is_alcohol_acceptor(participant: Participant) -> bool:
        return bool(
            participant.smiles
            and participant.has_moiety(Moiety.HYDROXYL)
            and not participant.is_thioester()
        )

    @staticmethod
    def _phosphorus_count(participant: Participant) -> int:
        """Count phosphorus atoms in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 15)

    @classmethod
    def _phosphoric_anhydride_count(cls, participant: Participant) -> int:
        mol = participant.get_mol()
        if mol is None or cls.PHOSPHORIC_ANHYDRIDE_PATTERN is None:
            return 0
        return len(mol.GetSubstructMatches(cls.PHOSPHORIC_ANHYDRIDE_PATTERN))

    @classmethod
    def _is_acyl_phosphate(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None or cls.ACYL_PHOSPHATE_PATTERN is None:
            return False
        return mol.HasSubstructMatch(cls.ACYL_PHOSPHATE_PATTERN)
