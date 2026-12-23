"""Intramolecular oxidoreductase reaction classification.

EC 5.3: Intramolecular oxidoreductases (isomerases that catalyze internal redox).
These enzymes catalyze hydrogen transfer within a single molecule.

Patterns:
- Aldose ⟷ Ketose (e.g., glucose-6-phosphate ⟷ fructose-6-phosphate)
- Keto-enol tautomerization
- Double bond migration
"""

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.cis_trans_isomerases import has_cis_trans_isomerase_context
from autarch.ontology.intramolecular_oxidoreductase_interconverting_aldoses_and_ketoses import (
    IntramolecularOxidoreductaseInterconvertingAldosesAndKetoses,
)
from autarch.ontology.intramolecular_oxidoreductase_transposing_c_c_bonds import (
    IntramolecularOxidoreductaseTransposingCCBonds,
)
from autarch.ontology.isomerase import Isomerase


class IntramolecularOxidoreductase(Isomerase):
    """intramolecular oxidoreductase

    EC 5.3.x.x includes:
    - Aldose-ketose isomerases (5.3.1): glucose-6-P ⟷ fructose-6-P
    - Keto-enol tautomerases (5.3.2): oxaloacetate (keto) ⟷ enol-oxaloacetate
    - Double bond isomerases (5.3.3): Δ5 → Δ4 steroid isomerase
    - S-S bond isomerases (5.3.4): protein disulfide isomerase

    Examples:
    - D-glucose 6-phosphate = D-fructose 6-phosphate
    - Prostaglandin A1 = prostaglandin C1
    """

    GO_ID = "GO:0016860"  # intramolecular oxidoreductase activity
    EC_NUMBER_PREFIX = "5.3.-.-"
    CHILD_CLASSES = (
        IntramolecularOxidoreductaseInterconvertingAldosesAndKetoses,
        IntramolecularOxidoreductaseTransposingCCBonds,
    )
    EPOXIDE_PATTERN = Chem.MolFromSmarts("[O;r3]1[C;r3][C;r3]1")
    CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
    HYDROXYL_PATTERN = Chem.MolFromSmarts("[O;H1][C;!$(C=O)]")
    ALKENE_PATTERN = Chem.MolFromSmarts("[C;!a]=[C;!a]")
    PHOSPHATE_PATTERN = Chem.MolFromSmarts(
        "[PX4](=[OX1])([OX2,OX1-])([OX2,OX1-])[OX2,OX1-]"
    )
    CYCLIC_ETHER_PATTERN = Chem.MolFromSmarts("[O;R][C;R]")
    CARBOXYLATE_PATTERN = Chem.MolFromSmarts("[CX3](=O)[O;H1,-]")
    AROMATIC_ATOM_PATTERN = Chem.MolFromSmarts("[a]")
    ALIPHATIC_RING_CARBON_PATTERN = Chem.MolFromSmarts("[C;R;!a]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an intramolecular oxidoreductase.

        Strategy:
        1. Must be 1 → 1 stoichiometry (isomerization)
        2. No external cofactors (internal H transfer)
        3. Look for characteristic aldose-ketose or keto-enol patterns
        """
        # Must be 1 → 1 (isomerization)
        if (
            len(reaction.left_participants) != 1
            or len(reaction.right_participants) != 1
        ):
            return ClassificationResult(
                is_member=False, explanation="Not 1→1 stoichiometry - not isomerization"
            )

        for child_class in self.CHILD_CLASSES:
            child_result = child_class().check_membership(reaction)
            if child_result.is_member:
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        f"Intramolecular oxidoreductase via {child_class.__name__}: "
                        f"{child_result.explanation}"
                    ),
                )

        substrate = reaction.left_participants[0]
        product = reaction.right_participants[0]

        # Same ChEBI ID means no reaction
        if substrate.chebi_id and substrate.chebi_id == product.chebi_id:
            return ClassificationResult(
                is_member=False, explanation="Same compound on both sides"
            )

        if self._has_epoxide_carbonyl_isomerization(substrate, product):
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: epoxide-carbonyl isomerization with conserved heavy atoms",
            )

        if self._has_keto_enol_phosphate_tautomerization(substrate, product):
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: phosphate-backed keto-enol tautomerization",
            )

        if self._has_aromatic_cyclic_ether_oxoacid_isomerization(
            substrate, product
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: aromatic cyclic ether to oxoacid isomerization",
            )

        if self._has_small_cyclic_oxygen_enone_tautomerization(substrate, product):
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: small cyclic oxygen enone tautomerization",
            )

        # Aldose-ketose isomerase patterns (EC 5.3.1)
        aldose_patterns = [
            "glucose",
            "mannose",
            "galactose",
            "ribose",
            "arabinose",
            "xylose",
            "aldose",
            "aldohexose",
            "aldopentose",
        ]
        ketose_patterns = [
            "fructose",
            "ribulose",
            "xylulose",
            "ketose",
            "ketohexose",
            "ketopentose",
        ]

        substrate_name = substrate.name.lower() if substrate.name else ""
        product_name = product.name.lower() if product.name else ""
        reaction_label = reaction.label.lower() if reaction.label else ""
        reaction_text = " ".join([substrate_name, product_name, reaction_label])

        has_aldose = any(
            ap in substrate_name or ap in product_name for ap in aldose_patterns
        )
        has_ketose = any(
            kp in substrate_name or kp in product_name for kp in ketose_patterns
        )

        if has_aldose and has_ketose:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: aldose-ketose isomerase",
            )

        # Sugar-phosphate isomerase (common form of 5.3.1)
        sugar_phosphates = ["phosphate", "6-phosphate", "1-phosphate"]
        (
            any(sp in substrate_name for sp in sugar_phosphates)
            and any(sp in product_name for sp in sugar_phosphates)
        )

        sugar_pair_patterns = [
            ("glucose", "fructose"),
            ("mannose", "fructose"),
            ("ribose", "ribulose"),
            ("xylose", "xylulose"),
            ("arabinose", "ribulose"),
            ("glucuronate", "fructuronate"),
        ]

        is_sugar_isomerization = any(
            (s1 in substrate_name and s2 in product_name)
            or (s2 in substrate_name and s1 in product_name)
            or (s1 in reaction_text and s2 in reaction_text)
            for s1, s2 in sugar_pair_patterns
        )

        if is_sugar_isomerization:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: sugar isomerase",
            )

        if "enol-" in reaction_text or " enol" in reaction_text:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: keto-enol tautomerase",
            )

        # Prostaglandin/eicosanoid double bond isomerization (EC 5.3.3)
        eicosanoid_patterns = ["prostaglandin", "leukotriene", "thromboxane"]
        has_eicosanoid = any(ep in reaction_text for ep in eicosanoid_patterns)

        if has_eicosanoid:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: eicosanoid isomerase",
            )

        # Carotenoid/terpenoid isomerization (violaxanthin → neoxanthin)
        carotenoid_patterns = ["xanthin", "carotene", "retinal", "lycopene"]
        has_carotenoid = any(
            cp in substrate_name or cp in product_name for cp in carotenoid_patterns
        )

        if has_carotenoid:
            if has_cis_trans_isomerase_context(reaction):
                return ClassificationResult(
                    is_member=False,
                    explanation="Pure carotenoid cis-trans isomerization is not intramolecular oxidoreductase activity",
                )
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: carotenoid isomerase",
            )

        # Steroid isomerization (delta-isomerase)
        steroid_patterns = ["steroid", "pregn", "androst", "estro", "cholest"]
        has_steroid = any(
            sp in substrate_name or sp in product_name for sp in steroid_patterns
        )

        if has_steroid:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular oxidoreductase: steroid isomerase",
            )

        return ClassificationResult(
            is_member=False, explanation="No intramolecular oxidoreductase pattern"
        )

    @classmethod
    def _has_epoxide_carbonyl_isomerization(
        cls, left: Participant, right: Participant
    ) -> bool:
        """Detect EC 5.3 epoxide-carbonyl rearrangements."""
        if left.get_mol() is None or right.get_mol() is None:
            return False

        if cls._heavy_atom_counts(left) != cls._heavy_atom_counts(right):
            return False

        left_epoxides = cls._pattern_count(left, cls.EPOXIDE_PATTERN)
        right_epoxides = cls._pattern_count(right, cls.EPOXIDE_PATTERN)
        left_carbonyls = cls._pattern_count(left, cls.CARBONYL_PATTERN)
        right_carbonyls = cls._pattern_count(right, cls.CARBONYL_PATTERN)

        left_to_right = left_epoxides > right_epoxides and right_carbonyls > left_carbonyls
        right_to_left = right_epoxides > left_epoxides and left_carbonyls > right_carbonyls
        if not (left_to_right or right_to_left):
            return False

        epoxide_side = left if left_to_right else right
        carbonyl_side = right if left_to_right else left

        if cls._pattern_count(carbonyl_side, cls.ALKENE_PATTERN) > cls._pattern_count(
            epoxide_side, cls.ALKENE_PATTERN
        ):
            return False

        if cls._ring_count(carbonyl_side) > cls._ring_count(epoxide_side):
            return False

        is_large_isoprenoid = cls._carbon_count(epoxide_side) >= 25
        forms_larger_aliphatic_ring_system = cls._pattern_count(
            carbonyl_side, cls.ALIPHATIC_RING_CARBON_PATTERN
        ) > cls._pattern_count(epoxide_side, cls.ALIPHATIC_RING_CARBON_PATTERN)
        return not (is_large_isoprenoid and forms_larger_aliphatic_ring_system)

    @classmethod
    def _has_keto_enol_phosphate_tautomerization(
        cls, left: Participant, right: Participant
    ) -> bool:
        """Detect phosphate-retaining keto-enol tautomerizations."""
        if left.get_mol() is None or right.get_mol() is None:
            return False

        if cls._heavy_atom_counts(left) != cls._heavy_atom_counts(right):
            return False

        if not (
            cls._pattern_count(left, cls.PHOSPHATE_PATTERN) > 0
            and cls._pattern_count(right, cls.PHOSPHATE_PATTERN) > 0
        ):
            return False

        left_carbonyls = cls._pattern_count(left, cls.CARBONYL_PATTERN)
        right_carbonyls = cls._pattern_count(right, cls.CARBONYL_PATTERN)
        left_hydroxyls = cls._pattern_count(left, cls.HYDROXYL_PATTERN)
        right_hydroxyls = cls._pattern_count(right, cls.HYDROXYL_PATTERN)
        left_alkenes = cls._pattern_count(left, cls.ALKENE_PATTERN)
        right_alkenes = cls._pattern_count(right, cls.ALKENE_PATTERN)

        left_keto_to_right_enol = (
            left_carbonyls == right_carbonyls + 1
            and right_hydroxyls == left_hydroxyls + 1
            and right_alkenes == left_alkenes + 1
        )
        right_keto_to_left_enol = (
            right_carbonyls == left_carbonyls + 1
            and left_hydroxyls == right_hydroxyls + 1
            and left_alkenes == right_alkenes + 1
        )
        return left_keto_to_right_enol or right_keto_to_left_enol

    @classmethod
    def _has_aromatic_cyclic_ether_oxoacid_isomerization(
        cls, left: Participant, right: Participant
    ) -> bool:
        """Detect aromatic cyclic ether ring-opening to an oxo-acid tautomer."""
        if left.get_mol() is None or right.get_mol() is None:
            return False

        if cls._heavy_atom_counts(left) != cls._heavy_atom_counts(right):
            return False

        if not (
            cls._pattern_count(left, cls.CARBOXYLATE_PATTERN) > 0
            and cls._pattern_count(right, cls.CARBOXYLATE_PATTERN) > 0
        ):
            return False

        left_aromatics = cls._pattern_count(left, cls.AROMATIC_ATOM_PATTERN)
        right_aromatics = cls._pattern_count(right, cls.AROMATIC_ATOM_PATTERN)
        if left_aromatics != right_aromatics or left_aromatics < 6:
            return False

        if cls._pattern_count(left, cls.ALKENE_PATTERN) != cls._pattern_count(
            right, cls.ALKENE_PATTERN
        ):
            return False

        return cls._is_cyclic_ether_oxoacid_direction(
            left, right
        ) or cls._is_cyclic_ether_oxoacid_direction(right, left)

    @classmethod
    def _is_cyclic_ether_oxoacid_direction(
        cls, cyclic_side: Participant, oxoacid_side: Participant
    ) -> bool:
        """Return True when cyclic ether evidence shifts to oxo-acid evidence."""
        return (
            cls._pattern_count(oxoacid_side, cls.CARBONYL_PATTERN)
            == cls._pattern_count(cyclic_side, cls.CARBONYL_PATTERN) + 1
            and cls._pattern_count(cyclic_side, cls.HYDROXYL_PATTERN)
            == cls._pattern_count(oxoacid_side, cls.HYDROXYL_PATTERN) + 1
            and cls._pattern_count(cyclic_side, cls.CYCLIC_ETHER_PATTERN)
            > cls._pattern_count(oxoacid_side, cls.CYCLIC_ETHER_PATTERN)
            and cls._ring_count(cyclic_side) > cls._ring_count(oxoacid_side)
        )

    @classmethod
    def _has_small_cyclic_oxygen_enone_tautomerization(
        cls, left: Participant, right: Participant
    ) -> bool:
        """Detect small C/O-only cyclic enone tautomerizations."""
        if left.get_mol() is None or right.get_mol() is None:
            return False

        heavy_atoms = cls._heavy_atom_counts(left)
        if heavy_atoms != cls._heavy_atom_counts(right):
            return False

        if set(heavy_atoms) - {6, 8}:
            return False

        if not (5 <= heavy_atoms[6] <= 7 and heavy_atoms[8] >= 3):
            return False

        if cls._ring_count(left) != 1 or cls._ring_count(right) != 1:
            return False

        if (
            cls._pattern_count(left, cls.AROMATIC_ATOM_PATTERN) > 0
            or cls._pattern_count(right, cls.AROMATIC_ATOM_PATTERN) > 0
        ):
            return False

        if (
            cls._pattern_count(left, cls.CARBOXYLATE_PATTERN) > 0
            or cls._pattern_count(right, cls.CARBOXYLATE_PATTERN) > 0
        ):
            return False

        if cls._nonisomeric_smiles(left) == cls._nonisomeric_smiles(right):
            return False

        return (
            cls._same_positive_pattern_count(left, right, cls.CARBONYL_PATTERN)
            and cls._same_positive_pattern_count(left, right, cls.HYDROXYL_PATTERN)
            and cls._same_positive_pattern_count(left, right, cls.ALKENE_PATTERN)
            and cls._same_positive_pattern_count(left, right, cls.CYCLIC_ETHER_PATTERN)
        )

    @classmethod
    def _same_positive_pattern_count(
        cls, left: Participant, right: Participant, pattern: Chem.Mol | None
    ) -> bool:
        """Return True when both participants have the same nonzero count."""
        left_count = cls._pattern_count(left, pattern)
        return left_count > 0 and left_count == cls._pattern_count(right, pattern)

    @staticmethod
    def _heavy_atom_counts(participant: Participant) -> Counter[int]:
        """Count heavy atoms by atomic number."""
        mol = participant.get_mol()
        if mol is None:
            return Counter()
        return Counter(
            atom.GetAtomicNum() for atom in mol.GetAtoms() if atom.GetAtomicNum() != 1
        )

    @staticmethod
    def _carbon_count(participant: Participant) -> int:
        """Count carbon atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)

    @staticmethod
    def _ring_count(participant: Participant) -> int:
        """Count rings in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return mol.GetRingInfo().NumRings()

    @staticmethod
    def _pattern_count(participant: Participant, pattern: Chem.Mol | None) -> int:
        """Count substructure matches in one participant."""
        mol = participant.get_mol()
        if mol is None or pattern is None:
            return 0
        return len(mol.GetSubstructMatches(pattern))

    @staticmethod
    def _nonisomeric_smiles(participant: Participant) -> str:
        """Return canonical SMILES without stereochemical annotations."""
        mol = participant.get_mol()
        if mol is None:
            return ""
        return Chem.MolToSmiles(mol, isomericSmiles=False)
