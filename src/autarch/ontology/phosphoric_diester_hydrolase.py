"""Phosphoric diester hydrolase reaction classification.

Phosphoric diester hydrolases (EC 3.1.4) are hydrolases acting on phosphoric diester bonds.
They cleave P-O-C bonds in phosphodiesters.

Pattern: phosphodiester + H2O → alcohol + phosphomonoester
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.hydrolase import Hydrolase
from autarch.molecules import (
    CHEBI_H2O,
)


class PhosphoricDiesterHydrolase(Hydrolase):
    """Classifier for phosphoric diester hydrolase reactions.

    EC 3.1.4.x includes:
    - Phospholipase C: phosphatidylcholine → diacylglycerol + phosphocholine
    - Phospholipase D: phosphatidylcholine → phosphatidate + choline
    - Cyclic nucleotide phosphodiesterase: cAMP → AMP
    - Sphingomyelin phosphodiesterase

    Examples:
    - Phosphatidylcholine + H2O → DAG + phosphocholine
    - cAMP + H2O → AMP
    """

    GO_ID = "GO:0008081"  # phosphoric diester hydrolase activity
    EC_NUMBER_PREFIX = "3.1.4.-"  # Phosphoric diester hydrolases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a phosphoric diester hydrolase.

        Strategy:
        1. Must use water as substrate
        2. Look for phosphodiester substrates (phospholipids, cyclic nucleotides)
        3. Products include phosphomonoester + alcohol OR cyclic → linear
        """
        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        # Must use water
        has_water = any(
            p.chebi_id == CHEBI_H2O
            for p in reaction.left_participants
        )

        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No water substrate - phosphoric diester hydrolases are hydrolases"
            )

        structural_result = self._check_structural_phosphodiester_cleavage(
            reaction.left_participants,
            reaction.right_participants,
        )
        if structural_result is not None:
            return structural_result

        # Check for phosphodiester substrates by label patterns when structural
        # information is unavailable or generic.
        phosphodiester_patterns = [
            "phosphatidyl", "phospholipid", "sphingomyelin",
            "glycero-3-phospho", "glycerophospho",
            "diacyl-sn-glycero-3-phospho", "phosphodiester",
            "cyclophospho", "cyclic phosphate", "c-di-gmp",
        ]

        has_phosphodiester = any(pat in substrate_str for pat in phosphodiester_patterns)

        # Check for phospholipase products
        phospholipase_products = [
            "diacylglycerol", "diglyceride", "dag",
            "phosphatidate", "phosphatidic acid",
            "phosphocholine", "phosphoethanolamine",
            "choline", "ethanolamine",
            "ceramide", "sphingosine"
        ]

        has_phospholipase_product = any(pat in product_str for pat in phospholipase_products)

        # Check for cyclic nucleotide phosphodiesterase pattern
        # cAMP → AMP, cGMP → GMP
        cyclic_nucleotides = ["cyclic amp", "cyclic gmp", "camp", "cgmp",
                             "3',5'-cyclic", "adenosine 3',5'-cyclic"]
        linear_nucleotides = ["amp", "gmp", "adenosine 5'-monophosphate",
                             "guanosine 5'-monophosphate"]

        has_cyclic_substrate = any(cn in substrate_str for cn in cyclic_nucleotides)

        has_linear_product = any(ln in product_str for ln in linear_nucleotides)

        if has_phosphodiester and has_phospholipase_product:
            # Determine specific phospholipase type
            if "diacylglycerol" in product_str:
                return ClassificationResult(
                    is_member=True,
                    explanation="Phosphoric diester hydrolase: phospholipase C-type (-> DAG + phospho-alcohol)"
                )
            elif "phosphatidat" in product_str:
                return ClassificationResult(
                    is_member=True,
                    explanation="Phosphoric diester hydrolase: phospholipase D-type (-> phosphatidate + alcohol)"
                )
            else:
                return ClassificationResult(
                    is_member=True,
                    explanation="Phosphoric diester hydrolase: phospholipid hydrolysis"
                )

        if has_cyclic_substrate and has_linear_product:
            return ClassificationResult(
                is_member=True,
                explanation="Phosphoric diester hydrolase: cyclic nucleotide -> linear nucleotide"
            )

        if has_phosphodiester:
            return ClassificationResult(
                is_member=True,
                explanation="Phosphoric diester hydrolase: phosphoric diester hydrolysis"
            )

        # Note: "glycerol phosphate" alone is a MONOester (phosphatase substrate),
        # not a DIester. Don't match simple glycerol + phosphate patterns.

        return ClassificationResult(
            is_member=False,
            explanation="No phosphodiester hydrolysis pattern"
        )

    def _check_structural_phosphodiester_cleavage(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult | None:
        """Check for hydrolytic loss of one phosphate O-C ester linkage."""
        left_profiles = self._unique_phosphate_oxygen_carbon_link_profiles(
            left_participants,
        )
        right_profiles = self._unique_phosphate_oxygen_carbon_link_profiles(
            right_participants,
        )
        if not left_profiles and not right_profiles:
            return None

        left_total = sum(total for total, _ in left_profiles)
        right_total = sum(total for total, _ in right_profiles)
        left_has_single_phosphorus_diester = any(
            max_links_on_single_phosphorus == 2
            for _, max_links_on_single_phosphorus in left_profiles
        )
        if left_has_single_phosphorus_diester and left_total > right_total:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Phosphoric diester hydrolase: hydrolysis decreases "
                    "phosphate O-C ester linkages"
                ),
            )

        if left_total or right_total:
            return ClassificationResult(
                is_member=False,
                explanation="No phosphodiester P-O-C bond hydrolysis detected",
            )

        return None

    def _unique_phosphate_oxygen_carbon_link_profiles(
        self,
        participants: list[Participant],
    ) -> list[tuple[int, int]]:
        """Return nonzero link profiles, ignoring duplicate generic participants."""
        profiles: list[tuple[int, int]] = []
        seen: set[str] = set()
        for participant in participants:
            profile = self._phosphate_oxygen_carbon_link_profile(participant)
            if profile == (0, 0):
                continue
            key = participant.chebi_id or participant.smiles or participant.inchi
            if key is not None:
                if key in seen:
                    continue
                seen.add(key)
            profiles.append(profile)
        return profiles

    @classmethod
    def _phosphate_oxygen_carbon_link_profile(cls, participant: Participant) -> tuple[int, int]:
        """Return total P-O-C/R ester links and the maximum on one phosphorus."""
        mol = participant.get_mol()
        if mol is None:
            return 0, 0

        total = 0
        max_links_on_single_phosphorus = 0
        for phosphorus in mol.GetAtoms():
            if phosphorus.GetAtomicNum() != 15:
                continue
            phosphorus_link_count = 0
            for oxygen in phosphorus.GetNeighbors():
                if oxygen.GetAtomicNum() != 8:
                    continue
                if any(
                    neighbor.GetAtomicNum() == 0
                    or (
                        neighbor.GetAtomicNum() == 6
                        and not cls._is_carbonyl_carbon(neighbor)
                    )
                    for neighbor in oxygen.GetNeighbors()
                    if neighbor.GetIdx() != phosphorus.GetIdx()
                ):
                    phosphorus_link_count += 1
            total += phosphorus_link_count
            max_links_on_single_phosphorus = max(
                max_links_on_single_phosphorus,
                phosphorus_link_count,
            )
        return total, max_links_on_single_phosphorus

    @staticmethod
    def _is_carbonyl_carbon(atom) -> bool:
        if atom.GetAtomicNum() != 6:
            return False
        return any(
            bond.GetBondTypeAsDouble() == 2.0
            and bond.GetOtherAtom(atom).GetAtomicNum() == 8
            for bond in atom.GetBonds()
        )
