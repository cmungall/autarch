"""hydrolase activity, hydrolyzing O-glycosyl compounds.

Catalysis of the hydrolysis of any O-glycosyl bond.
"""

from typing import ClassVar, Optional

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
)
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.hydrolase_acting_on_glycosyl_bonds import (
    HydrolaseActingOnGlycosylBonds,
    has_named_glycosidic_hydrolysis_label,
)

CHEBI_ACETATE = "CHEBI:30089"
EXCLUDED_CARRIER_IDS = {
    CHEBI_COA,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
}
TEXT_O_GLYCOSIDE_SUBSTRATE_MARKERS = ("glucopyranosyl ester",)


class HydrolaseHydrolyzingOGlycosylCompounds(Hydrolase):
    """hydrolase activity, hydrolyzing O-glycosyl compounds.

    Catalysis of the hydrolysis of any O-glycosyl bond.
    """

    GO_ID = "GO:0004553"
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "3.2.1.-"
    SUGAR_CHEBIS = {
        "CHEBI:4167",
        "CHEBI:15903",
        "CHEBI:16551",
        "CHEBI:27667",
        "CHEBI:17218",
        "CHEBI:18079",
        "CHEBI:47013",
        "CHEBI:28009",
        "CHEBI:35418",
    }
    HYDROXYL_PATTERN = Chem.MolFromSmarts("[OX2H]")
    EXOCYCLIC_O_GLYCOSIDE_C_PATTERN = Chem.MolFromSmarts(
        "[C;R][O;X2;!R][#6;!$([#6]=[OX1])]"
    )
    EXOCYCLIC_O_GLYCOSIDE_P_PATTERN = Chem.MolFromSmarts("[C;R][O;X2;!R][PX4]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of an O-glycosidic bond."""
        if HydrolaseActingOnGlycosylBonds._has_cyclic_glycosidic_anhydride_hydrolysis(
            reaction
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "O-glycosyl hydrolase: cyclic glycosidic anhydride "
                    "ring-opening hydrolysis"
                ),
            )

        if self._has_named_protein_glycan_o_glycosidic_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "O-glycosyl hydrolase: named protein-glycan O-glycosidic hydrolysis"
                ),
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase: {parent_result.explanation}",
            )

        has_water = any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        )
        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No water reactant - not O-glycosyl hydrolysis",
            )

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id != CHEBI_H_PLUS
        ]

        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        if chebis & EXCLUDED_CARRIER_IDS:
            return ClassificationResult(
                is_member=False,
                explanation="CoA or redox cofactor hydrolysis is not O-glycosyl hydrolysis",
            )
        if self._has_coa_or_thioester_context(reaction.all_participants()):
            return ClassificationResult(
                is_member=False,
                explanation="CoA thioester hydrolysis is not O-glycosyl hydrolysis",
            )
        if self._has_trna_context(reaction.all_participants()):
            return ClassificationResult(
                is_member=False,
                explanation="Aminoacyl-tRNA hydrolysis is not O-glycosyl hydrolysis",
            )
        if any(participant.chebi_id == CHEBI_ACETATE for participant in right_core):
            return ClassificationResult(
                is_member=False,
                explanation="Acetate release indicates deacetylation rather than O-glycosyl bond hydrolysis",
            )

        has_o_glycoside_substrate = any(
            self._is_o_glycosidic_substrate(participant) for participant in left_core
        ) or self._has_named_o_glycosidic_substrate(reaction, left_core)
        if not has_o_glycoside_substrate:
            return ClassificationResult(
                is_member=False,
                explanation="No O-glycosidic substrate detected",
            )

        has_sugar_like_product = any(
            self._is_sugar_like(participant) for participant in right_core
        )
        if not has_sugar_like_product:
            return ClassificationResult(
                is_member=False,
                explanation="No sugar-like hydrolysis product detected",
            )
        if not self._has_released_o_glycosyl_fragment(left_core, right_core):
            return ClassificationResult(
                is_member=False,
                explanation="No released sugar fragment or O-glycosidic bond loss detected",
            )

        organic_products = [
            participant
            for participant in right_core
            if self._is_organic_product(participant)
        ]
        if len(organic_products) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="O-glycosyl hydrolysis should yield two organic product fragments rather than simple deprotection products",
            )

        return ClassificationResult(
            is_member=True,
            explanation="O-glycosyl hydrolase: water-dependent cleavage of an O-glycosidic bond",
        )

    @classmethod
    def _is_sugar_like(cls, participant: Participant) -> bool:
        if participant.chebi_id in cls.SUGAR_CHEBIS:
            return True
        mol = participant.get_mol()
        if mol is None or cls.HYDROXYL_PATTERN is None:
            return False
        oxygen_count = sum(atom.GetAtomicNum() == 8 for atom in mol.GetAtoms())
        hydroxyl_count = len(mol.GetSubstructMatches(cls.HYDROXYL_PATTERN))
        has_ring_oxygen = any(
            atom.GetAtomicNum() == 8 and atom.IsInRing() for atom in mol.GetAtoms()
        )
        return oxygen_count >= 4 and hydroxyl_count >= 2 and has_ring_oxygen

    @classmethod
    def _is_o_glycosidic_substrate(cls, participant: Participant) -> bool:
        """Check for an O-glycosidic linkage without using labels."""
        if not participant.smiles:
            return False
        mol = participant.get_mol()
        if mol is None:
            return False
        if not cls._is_sugar_like(participant):
            return False
        patterns = (
            cls.EXOCYCLIC_O_GLYCOSIDE_C_PATTERN,
            cls.EXOCYCLIC_O_GLYCOSIDE_P_PATTERN,
        )
        return any(
            pattern is not None and mol.HasSubstructMatch(pattern)
            for pattern in patterns
        )

    @classmethod
    def _has_released_o_glycosyl_fragment(
        cls,
        left_core: list[Participant],
        right_core: list[Participant],
    ) -> bool:
        """Return True when hydrolysis releases sugar or reduces glycosidic links."""
        if any(
            cls._is_sugar_like(participant)
            and cls._o_glycosidic_link_count(participant) == 0
            for participant in right_core
        ):
            return True
        return cls._total_o_glycosidic_link_count(
            left_core
        ) > cls._total_o_glycosidic_link_count(right_core)

    @classmethod
    def _total_o_glycosidic_link_count(cls, participants: list[Participant]) -> int:
        """Count supported exocyclic O-glycosidic links across participants."""
        return sum(
            cls._o_glycosidic_link_count(participant) for participant in participants
        )

    @classmethod
    def _o_glycosidic_link_count(cls, participant: Participant) -> int:
        """Count supported exocyclic O-glycosidic links in one participant."""
        if not participant.smiles:
            return 0
        mol = participant.get_mol()
        if mol is None or not cls._is_sugar_like(participant):
            return 0
        patterns = (
            cls.EXOCYCLIC_O_GLYCOSIDE_C_PATTERN,
            cls.EXOCYCLIC_O_GLYCOSIDE_P_PATTERN,
        )
        return sum(
            len(mol.GetSubstructMatches(pattern))
            for pattern in patterns
            if pattern is not None
        )

    @staticmethod
    def _has_trna_context(participants: list[Participant]) -> bool:
        """Return True for aminoacyl-tRNA ester hydrolysis contexts."""
        return any(
            "trna" in (participant.name or "").casefold()
            for participant in participants
        )

    @staticmethod
    def _has_coa_or_thioester_context(participants: list[Participant]) -> bool:
        """Return True for CoA-linked thioester hydrolysis contexts."""
        return any(
            participant.is_thioester() or "coa" in (participant.name or "").casefold()
            for participant in participants
        )

    @staticmethod
    def _has_named_o_glycosidic_substrate(
        reaction: Reaction,
        left_core: list[Participant],
    ) -> bool:
        """Return True for supported named O-glycoside substrate descriptors."""
        label_substrate = (reaction.label or "").partition("=")[0].casefold()
        substrate_text = " ".join(
            [label_substrate]
            + [(participant.name or "").casefold() for participant in left_core]
        )
        return any(
            marker in substrate_text for marker in TEXT_O_GLYCOSIDE_SUBSTRATE_MARKERS
        )

    @staticmethod
    def _has_named_protein_glycan_o_glycosidic_hydrolysis(
        reaction: Reaction,
    ) -> bool:
        """Return True for label-evident O-glycan trimming on proteins."""
        label = (reaction.label or "").casefold()
        if not has_named_glycosidic_hydrolysis_label(label):
            return False
        if "[protein]" not in label:
            return False
        if "(1->" not in label and "(1<->" not in label:
            return False
        return "phospho" not in label

    @staticmethod
    def _is_organic_product(participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None:
            return False
        carbon_count = sum(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())
        return carbon_count >= 2
