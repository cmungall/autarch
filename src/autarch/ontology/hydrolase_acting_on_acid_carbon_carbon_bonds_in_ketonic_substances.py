"""Carbon-carbon bond hydrolase reaction classification.

C-C hydrolases (EC 3.7.1) cleave carbon-carbon bonds using water.
They typically act on diketones or keto-acids adjacent to carbonyl groups.

Pattern: R-CO-CH2-CO-R' + H2O → R-CO-OH + CH3-CO-R' (simplified)
"""

from abc import abstractmethod

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.hydrolase import Hydrolase
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H_PLUS,
)

# Common CC-hydrolase substrates
CHEBI_FUMARYLACETOACETATE = "CHEBI:18034"
CHEBI_ACETYLPYRUVATE = "CHEBI:15346"
CHEBI_ACETALDEHYDE = "CHEBI:15343"
COBALT_ATOMIC_NUM = 27


class HydrolaseActingOnAcidCarbonCarbonBondsInKetonicSubstances(Hydrolase):
    """Legacy implementation for hydrolase acting on carbon-carbon bonds in ketonic substances.

    EC 3.7.1.x includes:
    - Fumarylacetoacetase: fumarylacetoacetate + H2O → acetoacetate + fumarate
    - Acetylpyruvate hydrolase: acetylpyruvate + H2O → acetate + pyruvate
    - Kynureninase: L-kynurenine + H2O → anthranilate + L-alanine

    These enzymes cleave C-C bonds adjacent to carbonyl groups.

    Examples:
    - Fumarylacetoacetate + H2O → acetoacetate + fumarate
    - Acetylpyruvate + H2O → acetate + pyruvate
    """

    EC_NUMBER_PREFIX = "3.7.1.-"  # C-C hydrolases

    @abstractmethod
    def _implementation_only(self) -> None:
        """Mark this legacy implementation class as abstract."""

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a C-C hydrolase.

        Strategy:
        1. Must use water as substrate
        2. Products should be two smaller carbon-containing fragments
        3. Look for characteristic diketone/keto-acid substrates
        """
        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        # Must use water
        has_water = any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants)

        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No water substrate - C-C hydrolases are hydrolases",
            )

        # Check for characteristic substrates - ChEBI ID primary
        has_cc_substrate_chebi = any(
            p.chebi_id in {CHEBI_FUMARYLACETOACETATE, CHEBI_ACETYLPYRUVATE}
            for p in reaction.left_participants
        )

        # Fallback: label pattern matching
        cc_hydrolase_substrates = [
            "fumarylacetoacetate",
            "acetylpyruvate",
            "fumarylpyruvate",
            "acylpyruvate",
            "kynurenine",
            "oxaloacetate",
            "oxalosuccinate",
            "isocitrate",
            "phloretin",
            "dione",
            "diketone",
            "oxo",
        ]
        has_cc_substrate_label = any(
            s in substrate_str for s in cc_hydrolase_substrates
        )
        has_cc_substrate = has_cc_substrate_chebi or has_cc_substrate_label

        # Check for characteristic products (two carboxylic acids or ketones)
        carboxylic_products = [
            "acetate",
            "fumarate",
            "pyruvate",
            "oxalate",
            "succinate",
            "malate",
            "formate",
            "acetoacetate",
            "anthranilate",
            "alanine",
            "butanoate",
            "butyrate",
            "pentan-2-one",
            "2-oxopent",
            "benzoate",
            "phloretate",
            "trihydroxybenzene",
            "hydroxypenta",
            "hydroxyhexa",
            "propanoate",
        ]
        product_matches = sum(1 for cp in carboxylic_products if cp in product_str)

        cyclic_dione_ring_opening = (
            "cyclohexane" in substrate_str
            and "dione" in substrate_str
            and any(
                product in product_str for product in ["oxohexanoate", "glucuronate"]
            )
        )
        acylpyruvate_cleavage = (
            "acylpyruvate" in substrate_str
            and "pyruvate" in product_str
            and "carboxylate" in product_str
        )

        # Exclude reactions that release NH4+ (these are usually lyases or deaminases)
        has_nh4 = any(x in product_str for x in ["ammonium", "nh4", "ammonia"])

        if has_nh4:
            return ClassificationResult(
                is_member=False,
                explanation="Releases NH4+ - lyase or deaminase, not C-C hydrolase",
            )

        # Exclude thioesterases (release CoA)
        if "coa" in product_str:
            return ClassificationResult(
                is_member=False,
                explanation="Thioesterase (releases CoA) - not C-C hydrolase",
            )

        # Exclude esterases (produce alcohol + carboxylic acid from ester)
        ester_patterns = ["methyl ester", "ethyl ester", "acetoxy"]
        if any(ep in substrate_str for ep in ester_patterns):
            return ClassificationResult(
                is_member=False, explanation="Esterase - not C-C hydrolase"
            )

        # Exclude amidases (C-N cleavage, not C-C)
        amide_patterns = ["acetylaryl", "acetylamin", "amide"]
        if any(ap in substrate_str for ap in amide_patterns):
            return ClassificationResult(
                is_member=False,
                explanation="Amidase (C-N cleavage) - not C-C hydrolase",
            )

        # Exclude sulfur-containing reactions (H2S release)
        if "sulfide" in product_str or "h2s" in product_str:
            return ClassificationResult(
                is_member=False, explanation="Sulfur lyase - not C-C hydrolase"
            )

        # Nearby aldolases can expose pyruvate plus formylbenzoate but are not EC 3.7 hydrolysis.
        if "formylbenzoate" in product_str:
            return ClassificationResult(
                is_member=False,
                explanation="Aldolase-like formylbenzoate cleavage - not C-C hydrolase",
            )

        if self._has_precorrin_acetaldehyde_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="C-C hydrolase: corrinoid/precorrin acetaldehyde-releasing hydrolysis",
            )

        # C-C hydrolysis typically produces two distinct fragments
        if has_cc_substrate and product_matches >= 2:
            # Find which substrate pattern matched for explanation
            matched_substrate = next(
                (s for s in cc_hydrolase_substrates if s in substrate_str), "diketone"
            )
            return ClassificationResult(
                is_member=True,
                explanation=f"C-C hydrolase: {matched_substrate} cleavage",
            )

        if cyclic_dione_ring_opening:
            return ClassificationResult(
                is_member=True,
                explanation="C-C hydrolase: cyclic dione ring-opening hydrolysis",
            )

        if acylpyruvate_cleavage:
            return ClassificationResult(
                is_member=True, explanation="C-C hydrolase: acylpyruvate cleavage"
            )

        return ClassificationResult(
            is_member=False, explanation="No C-C bond hydrolysis pattern"
        )

    @classmethod
    def _has_precorrin_acetaldehyde_hydrolysis(cls, reaction: Reaction) -> bool:
        """Detect corrinoid C-C hydrolysis that releases acetaldehyde."""
        if not any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants):
            return False

        left_core = [
            p
            for p in reaction.left_participants
            if p.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_core = [
            p for p in reaction.right_participants if p.chebi_id != CHEBI_H_PLUS
        ]

        acetaldehyde_products = [p for p in right_core if cls._is_acetaldehyde(p)]
        non_acetaldehyde_products = [
            p for p in right_core if not cls._is_acetaldehyde(p)
        ]
        if (
            len(left_core) != 1
            or len(acetaldehyde_products) != 1
            or len(non_acetaldehyde_products) != 1
        ):
            return False

        substrate = left_core[0]
        product = non_acetaldehyde_products[0]
        acetaldehyde = acetaldehyde_products[0]
        if not cls._is_precorrin_like(substrate) or not cls._is_precorrin_like(product):
            return False

        return cls._atom_count(substrate, 6) == cls._atom_count(
            product, 6
        ) + cls._atom_count(acetaldehyde, 6) and cls._atom_count(
            substrate, 7
        ) == cls._atom_count(product, 7)

    @staticmethod
    def _is_acetaldehyde(participant: Participant) -> bool:
        return (
            participant.chebi_id == CHEBI_ACETALDEHYDE
            or (participant.name or "").casefold() == "acetaldehyde"
        )

    @classmethod
    def _is_precorrin_like(cls, participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None:
            return False
        return (
            "precorrin" in (participant.name or "").casefold()
            and cls._atom_count(participant, COBALT_ATOMIC_NUM) == 1
            and cls._atom_count(participant, 6) >= 35
            and cls._atom_count(participant, 7) >= 4
            and mol.GetRingInfo().NumRings() >= 4
        )

    @staticmethod
    def _atom_count(participant: Participant, atomic_number: int) -> int:
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)
