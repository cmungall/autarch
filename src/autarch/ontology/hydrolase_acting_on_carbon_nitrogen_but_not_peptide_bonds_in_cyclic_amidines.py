"""hydrolase acting on carbon-nitrogen but not peptide bonds in cyclic amidines.

Catalysis of the hydrolysis of any non-peptide carbon-nitrogen bond in a
cyclic amidine, a compound of the form R-C(=NH)-NH2.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_COA,
    CHEBI_DIPHOSPHATE,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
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
from autarch.ontology.hydrolase import Hydrolase


class HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines(Hydrolase):
    """hydrolase acting on carbon-nitrogen but not peptide bonds in cyclic amidines.

    Catalysis of the hydrolysis of any non-peptide carbon-nitrogen bond in a
    cyclic amidine, a compound of the form R-C(=NH)-NH2.
    """

    GO_ID = "GO:0016814"
    EC_NUMBER_PREFIX = "3.5.4.-"
    EXCLUDED_CHEBIS = {
        CHEBI_COA,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_FAD,
        CHEBI_FADH2,
        CHEBI_O2,
    }
    CHEBI_FORMATE = "CHEBI:15740"
    PHOSPHATE_PRODUCT_IDS = {CHEBI_PHOSPHATE, CHEBI_DIPHOSPHATE, "CHEBI:16838", "CHEBI:18367"}
    CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
    LINEAR_AMIDE_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[NX3;!R]")
    FORMAMIDE_PATTERN = Chem.MolFromSmarts("[CX3H1](=[OX1])[NX3]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolytic deamination within the EC 3.5.4 branch."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not cyclic amidine hydrolysis",
            )

        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        if chebis & self.EXCLUDED_CHEBIS:
            return ClassificationResult(
                is_member=False,
                explanation="Cofactor-driven chemistry indicates a different reaction class",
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
        """Evaluate one hydrolysis orientation."""
        if not any(participant.chebi_id == CHEBI_H2O for participant in left):
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine hydrolases require water as a reactant",
            )

        if any(participant.chebi_id in {CHEBI_NH3, CHEBI_NH4} for participant in right):
            return self._check_deamination_direction(left, right)

        return self._check_ring_opening_direction(left, right)

    def _check_deamination_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        """Evaluate one hydrolytic deamination orientation."""
        standard = self._check_standard_deamination_direction(left, right)
        if standard.is_member:
            return standard

        nucleotide = self._check_nucleotide_phosphohydrolase_deamination(left, right)
        if nucleotide.is_member:
            return nucleotide

        return standard

    def _check_standard_deamination_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        """Evaluate simple substrate-to-product cyclic-amidine deamination."""
        if not any(participant.chebi_id in {CHEBI_NH3, CHEBI_NH4} for participant in right):
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine hydrolases release ammonia or ammonium",
            )

        left_reactive = [
            participant
            for participant in left
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_reactive = [
            participant
            for participant in right
            if participant.chebi_id not in {CHEBI_NH3, CHEBI_NH4, CHEBI_H_PLUS}
        ]
        if len(left_reactive) != 1 or len(right_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine hydrolysis requires one substantive substrate and one substantive product",
            )

        substrate = left_reactive[0]
        product = right_reactive[0]
        substrate_mol = substrate.get_mol()
        product_mol = product.get_mol()
        if substrate_mol is None or product_mol is None:
            return ClassificationResult(
                is_member=False,
                explanation="Missing structural information for cyclic amidine substrates or products",
            )

        if substrate_mol.GetRingInfo().NumRings() == 0:
            return ClassificationResult(
                is_member=False,
                explanation="Substrate lacks the cyclic scaffold expected for EC 3.5.4 chemistry",
            )
        if self._ring_nitrogen_count(substrate) == 0:
            return ClassificationResult(
                is_member=False,
                explanation="Substrate lacks ring nitrogen atoms characteristic of cyclic amidine deaminase chemistry",
            )
        substrate_linear_amides = self._pattern_count(substrate, self.LINEAR_AMIDE_PATTERN)
        product_linear_amides = self._pattern_count(product, self.LINEAR_AMIDE_PATTERN)
        if product_linear_amides < substrate_linear_amides:
            return ClassificationResult(
                is_member=False,
                explanation="Linear amide hydrolysis belongs to a different hydrolase branch",
            )

        if self._carbon_count(product) != self._carbon_count(substrate):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolytic deamination should preserve the carbon skeleton",
            )

        if self._nitrogen_count(product) != self._nitrogen_count(substrate) - 1:
            return ClassificationResult(
                is_member=False,
                explanation="Product does not lose exactly one nitrogen atom",
            )

        if self._oxygen_count(product) != self._oxygen_count(substrate) + 1:
            return ClassificationResult(
                is_member=False,
                explanation="Product does not gain exactly one oxygen atom from hydrolysis",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Cyclic amidine hydrolase: water-driven deamination of a cyclic nitrogen scaffold",
        )

    def _check_nucleotide_phosphohydrolase_deamination(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        """Accept deamination coupled to nucleoside-triphosphate hydrolysis."""
        if not any(participant.chebi_id == CHEBI_DIPHOSPHATE for participant in right):
            return ClassificationResult(
                is_member=False,
                explanation="No diphosphate leaving group for coupled nucleotide deamination",
            )

        left_reactive = [
            participant
            for participant in left
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_reactive = [
            participant
            for participant in right
            if participant.chebi_id
            not in {CHEBI_NH3, CHEBI_NH4, CHEBI_H_PLUS} | self.PHOSPHATE_PRODUCT_IDS
        ]
        if len(left_reactive) != 1 or len(right_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination requires one nucleoside substrate and product",
            )

        substrate = left_reactive[0]
        product = right_reactive[0]
        if self._ring_nitrogen_count(substrate) == 0 or self._ring_nitrogen_count(product) == 0:
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination requires nitrogen heterocycles",
            )

        if self._carbon_count(product) != self._carbon_count(substrate):
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination should preserve the nucleobase carbon skeleton",
            )
        if self._nitrogen_count(product) != self._nitrogen_count(substrate) - 1:
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination does not lose exactly one nitrogen",
            )
        if self._atom_count(substrate, 15) - self._atom_count(product, 15) != 2:
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination did not release a diphosphate unit",
            )

        if not self._balanced_heavy_atoms(left, right, (6, 7, 8, 15)):
            return ClassificationResult(
                is_member=False,
                explanation="Coupled nucleotide deamination is not heavy-atom balanced",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Cyclic amidine hydrolase: deamination coupled to nucleotide diphosphate hydrolysis",
        )

    def _check_ring_opening_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        """Evaluate non-deaminating cyclic-amidine ring-opening hydrolysis."""
        left_reactive = [
            participant
            for participant in left
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        if len(left_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine ring opening requires one substantive substrate",
            )

        substrate = left_reactive[0]
        substrate_mol = substrate.get_mol()
        if substrate_mol is None:
            return ClassificationResult(
                is_member=False,
                explanation="Missing structural information for cyclic amidine substrate",
            )
        if substrate_mol.GetRingInfo().NumRings() < 2 or self._ring_nitrogen_count(substrate) == 0:
            return ClassificationResult(
                is_member=False,
                explanation="Substrate lacks the fused nitrogen-ring scaffold expected for cyclic amidine ring opening",
            )

        right_core = [
            participant
            for participant in right
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        allowed_byproducts = self.PHOSPHATE_PRODUCT_IDS | {self.CHEBI_FORMATE}
        disallowed_byproducts = [
            participant
            for participant in right_core
            if self._carbon_count(participant) == 0
            and participant.chebi_id not in allowed_byproducts
        ]
        if disallowed_byproducts:
            return ClassificationResult(
                is_member=False,
                explanation="Unsupported inorganic byproducts for cyclic amidine ring opening",
            )

        organic_products = [
            participant
            for participant in right_core
            if self._carbon_count(participant) > 1
            and participant.chebi_id != self.CHEBI_FORMATE
        ]
        if len(organic_products) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine ring opening requires one main organic product",
            )

        product = organic_products[0]
        product_mol = product.get_mol()
        if product_mol is None:
            return ClassificationResult(
                is_member=False,
                explanation="Missing structural information for cyclic amidine product",
            )
        if self._ring_nitrogen_count(product) == 0:
            return ClassificationResult(
                is_member=False,
                explanation="Ring-opening product lacks a retained nitrogen heterocycle",
            )

        if self._pattern_count(product, self.LINEAR_AMIDE_PATTERN) < self._pattern_count(
            substrate,
            self.LINEAR_AMIDE_PATTERN,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Linear amide loss indicates a different hydrolase branch",
            )

        if not self._balanced_heavy_atoms(left, right, (6, 7, 8, 15)):
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic amidine ring opening is not heavy-atom balanced",
            )

        substrate_ring_nitrogens = self._ring_nitrogen_count(substrate)
        product_ring_nitrogens = self._ring_nitrogen_count(product)
        ring_nitrogen_loss = product_ring_nitrogens < substrate_ring_nitrogens
        formamide_gain = self._pattern_count(product, self.FORMAMIDE_PATTERN) > self._pattern_count(
            substrate,
            self.FORMAMIDE_PATTERN,
        )
        carboxamide_gain = self._pattern_count(product, self.LINEAR_AMIDE_PATTERN) > self._pattern_count(
            substrate,
            self.LINEAR_AMIDE_PATTERN,
        )
        formate_loss = any(participant.chebi_id == self.CHEBI_FORMATE for participant in right) and (
            self._carbon_count(product) < self._carbon_count(substrate)
        )
        phosphorylated_substrate = self._atom_count(substrate, 15) > 0
        if not (
            formate_loss
            or (ring_nitrogen_loss and formamide_gain)
            or (ring_nitrogen_loss and carboxamide_gain and phosphorylated_substrate)
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No nitrogen-ring opening, formamide formation, or formate release detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Cyclic amidine hydrolase: water-driven nitrogen-ring opening or formyl hydrolysis",
        )

    @staticmethod
    def _carbon_count(participant: Participant) -> int:
        """Count carbon atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)

    @staticmethod
    def _nitrogen_count(participant: Participant) -> int:
        """Count nitrogen atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 7)

    @staticmethod
    def _oxygen_count(participant: Participant) -> int:
        """Count oxygen atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 8)

    @classmethod
    def _balanced_heavy_atoms(
        cls,
        left: list[Participant],
        right: list[Participant],
        atomic_numbers: tuple[int, ...],
    ) -> bool:
        """Check heavy-atom balance for selected elements, ignoring protons."""
        return all(
            cls._side_atom_count(left, atomic_number)
            == cls._side_atom_count(right, atomic_number)
            for atomic_number in atomic_numbers
        )

    @classmethod
    def _side_atom_count(cls, participants: list[Participant], atomic_number: int) -> int:
        """Count selected atoms across a reaction side with fixed stoichiometry."""
        return sum(cls._atom_count(participant, atomic_number) for participant in participants)

    @staticmethod
    def _atom_count(participant: Participant, atomic_number: int) -> int:
        """Count atoms with fixed stoichiometric multiplication."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return (
            sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)
            * max(participant.count, 1)
        )

    @staticmethod
    def _ring_nitrogen_count(participant: Participant) -> int:
        """Count nitrogens that are part of a ring system."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(
            1
            for atom in mol.GetAtoms()
            if atom.GetAtomicNum() == 7 and atom.IsInRing()
        )

    @staticmethod
    def _pattern_count(participant: Participant, pattern: Chem.Mol | None) -> int:
        """Count substructure matches for a participant."""
        mol = participant.get_mol()
        if mol is None or pattern is None:
            return 0
        return len(mol.GetSubstructMatches(pattern))
