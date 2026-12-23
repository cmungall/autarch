"""pyrophosphatase.

Catalysis of the hydrolysis of a phosphorus-oxygen-phosphorus bond in a
phosphoric anhydride substrate.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.hydrolase import Hydrolase


class Pyrophosphatase(Hydrolase):
    """pyrophosphatase.

    Catalysis of the hydrolysis of a phosphorus-oxygen-phosphorus bond in a
    phosphoric anhydride substrate.
    """

    GO_ID = "GO:0016462"  # pyrophosphatase activity
    EC_NUMBER_PREFIX = "3.6.1.-"
    SPECTATOR_LEFT_CHEBIS = {CHEBI_H2O, CHEBI_H_PLUS}
    SPECTATOR_RIGHT_CHEBIS = {CHEBI_H_PLUS}
    PHOSPHORIC_ANHYDRIDE_PATTERN = Chem.MolFromSmarts("[P][O][P]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of a single phosphoric anhydride substrate."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not pyrophosphatase",
            )

        if _has_generic_polyphosphate_chain_hydrolysis_label(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Pyrophosphatase: generic polyphosphate chain hydrolysis "
                    "to phosphate"
                ),
            )

        if _has_mrna_cap_triphosphate_pyrophosphatase_label(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Pyrophosphatase: mRNA cap triphosphate hydrolysis to "
                    "methylated guanosine phosphate and phosphorylated mRNA"
                ),
            )

        water_count = sum(
            participant.count
            for participant in reaction.left_participants
            if participant.chebi_id == CHEBI_H2O
        )
        if water_count == 0:
            return ClassificationResult(
                is_member=False,
                explanation="No water substrate - pyrophosphatases are hydrolases",
            )
        if water_count != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Pyrophosphatase chemistry hydrolyzes a single phosphoric anhydride bond with one water equivalent",
            )

        left_reactive = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in self.SPECTATOR_LEFT_CHEBIS
        ]
        right_reactive = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in self.SPECTATOR_RIGHT_CHEBIS
        ]

        if len(left_reactive) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Pyrophosphatase chemistry should hydrolyze a single phosphoric anhydride substrate",
            )

        substrate = left_reactive[0]
        substrate_p_count = self._atom_count(substrate, 15)
        if substrate_p_count < 2 or not self._has_phosphoric_anhydride(substrate):
            return ClassificationResult(
                is_member=False,
                explanation="Substrate lacks a phosphoric anhydride (P-O-P) bond",
            )

        phosphorus_products = [
            participant
            for participant in right_reactive
            if self._atom_count(participant, 15) > 0
        ]
        if (
            self._largest_anhydride_phosphorus_component_size(substrate)
            != substrate_p_count
        ):
            if not self._has_shrinking_anhydride_component(
                substrate, phosphorus_products
            ):
                return ClassificationResult(
                    is_member=False,
                    explanation="Substrate contains disconnected phosphorus domains beyond a single anhydride chain",
                )

        phosphorus_product_slots = sum(
            max(participant.count, 1) for participant in phosphorus_products
        )
        if phosphorus_product_slots < 2:
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolysis does not yield multiple phosphorus-bearing products",
            )

        has_nonphosphorus_product = any(
            self._atom_count(participant, 15) == 0 for participant in right_reactive
        )
        if has_nonphosphorus_product:
            return ClassificationResult(
                is_member=False,
                explanation="Additional non-phosphorus products indicate chemistry beyond phosphoric anhydride hydrolysis",
            )

        if self._is_organophosphorus(substrate) and not any(
            self._is_organophosphorus(participant)
            for participant in phosphorus_products
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Organic phosphorus substrate loses phosphate to an inorganic leaving group instead of phosphoric anhydride hydrolysis",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Pyrophosphatase: hydrolytic cleavage of a phosphoric anhydride into multiple phosphorus-bearing products",
        )

    @staticmethod
    def _atom_count(participant: Participant, atomic_num: int) -> int:
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_num)

    @classmethod
    def _is_organophosphorus(cls, participant: Participant) -> bool:
        return (
            cls._atom_count(participant, 15) > 0 and cls._atom_count(participant, 6) > 0
        )

    @classmethod
    def _has_phosphoric_anhydride(cls, participant: Participant) -> bool:
        if cls.PHOSPHORIC_ANHYDRIDE_PATTERN is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(
            cls.PHOSPHORIC_ANHYDRIDE_PATTERN
        )

    @classmethod
    def _has_shrinking_anhydride_component(
        cls,
        substrate: Participant,
        phosphorus_products: list[Participant],
    ) -> bool:
        """Check extra-phosphate substrates by the cleaved anhydride component."""
        substrate_component_sizes = cls._anhydride_phosphorus_component_sizes(substrate)
        if not substrate_component_sizes:
            return False

        organic_products = [
            product
            for product in phosphorus_products
            if cls._is_organophosphorus(product)
        ]
        if len(organic_products) != 1:
            return False

        product_component_sizes = cls._anhydride_phosphorus_component_sizes(
            organic_products[0]
        )
        largest_product_component = (
            max(product_component_sizes) if product_component_sizes else 1
        )
        if largest_product_component >= max(substrate_component_sizes):
            return False

        substrate_p_count = cls._atom_count(substrate, 15)
        product_p_count = sum(
            cls._atom_count(product, 15) * max(product.count, 1)
            for product in phosphorus_products
        )
        return product_p_count == substrate_p_count

    @staticmethod
    def _largest_anhydride_phosphorus_component_size(participant: Participant) -> int:
        component_sizes = Pyrophosphatase._anhydride_phosphorus_component_sizes(
            participant
        )
        return max(component_sizes, default=0)

    @staticmethod
    def _anhydride_phosphorus_component_sizes(participant: Participant) -> list[int]:
        mol = participant.get_mol()
        if mol is None:
            return []

        phosphorus_atoms = [
            atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 15
        ]
        if not phosphorus_atoms:
            return []

        adjacency: dict[int, set[int]] = {idx: set() for idx in phosphorus_atoms}
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() != 8:
                continue
            phosphorus_neighbors = [
                neighbor.GetIdx()
                for neighbor in atom.GetNeighbors()
                if neighbor.GetAtomicNum() == 15
            ]
            if len(phosphorus_neighbors) < 2:
                continue
            for index, phosphorus_idx in enumerate(phosphorus_neighbors):
                for other_idx in phosphorus_neighbors[index + 1 :]:
                    adjacency[phosphorus_idx].add(other_idx)
                    adjacency[other_idx].add(phosphorus_idx)

        visited: set[int] = set()
        component_sizes: list[int] = []
        for phosphorus_idx in phosphorus_atoms:
            if phosphorus_idx in visited:
                continue
            stack = [phosphorus_idx]
            component_size = 0
            while stack:
                current_idx = stack.pop()
                if current_idx in visited:
                    continue
                visited.add(current_idx)
                component_size += 1
                stack.extend(adjacency[current_idx] - visited)
            component_sizes.append(component_size)
        return component_sizes


def _has_generic_polyphosphate_chain_hydrolysis_label(reaction: Reaction) -> bool:
    """Recognize generic polyphosphate hydrolysis when no structure is available."""
    sides = _label_sides(reaction)
    if sides is None:
        return False

    left_label, right_label = sides
    return (
        "[phosphate](n+1)" in left_label
        and "n h2o" in left_label
        and "(n+1) phosphate" in right_label
        and "n h(+)" in right_label
    )


def _has_mrna_cap_triphosphate_pyrophosphatase_label(reaction: Reaction) -> bool:
    """Recognize generic mRNA-cap pyrophosphate cleavage labels."""
    sides = _label_sides(reaction)
    if sides is None:
        return False

    left_label, right_label = sides
    if (
        "5'-end (n(7)-methyl 5'-triphosphoguanosine)-ribonucleoside in mrna"
        not in left_label
        or "h2o" not in left_label
    ):
        return False

    return (
        "n(7)-methyl-gdp" in right_label
        and "5'-end phospho-ribonucleoside in mrna" in right_label
    ) or (
        "n(7)-methyl-gmp" in right_label
        and "5'-end diphospho-ribonucleoside in mrna" in right_label
    )


def _label_sides(reaction: Reaction) -> tuple[str, str] | None:
    """Return normalized reaction-label sides."""
    label = " ".join((reaction.label or "").casefold().split())
    if "=" not in label:
        return None
    left_label, right_label = label.split("=", maxsplit=1)
    return left_label, right_label
