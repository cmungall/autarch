"""Decarboxylase reaction classification using pattern DSL.

Decarboxylases are a specific type of lyase that remove CO2 from substrates.

History
-------

## 2025-12-21

Refactored to use SMARTS-based carboxylic acid detection (Moiety.CARBOXYL) via
Participant.is_carboxylic_acid() for substrate recognition. Name-based patterns
retained as supplementary detection.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.lyase import Lyase
from autarch.ontology.reaction_diff import ReactionDiff
from autarch.pattern_dsl import var, optional, match_patterns
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
    CHEBI_SAH,
    CHEBI_SAM,
    co2,
    h_plus,
    p,
)

CARBOXYL_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[OX1-,OX2H]")
CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
ALKENE_PATTERN = Chem.MolFromSmarts("[C;X3]=[C;X3]")
ALKYNE_PATTERN = Chem.MolFromSmarts("[C]#[C]")
ANHYDRIDE_PATTERN = Chem.MolFromSmarts("[CX3](=O)O[CX3](=O)")
CYCLIC_ESTER_PATTERN = Chem.MolFromSmarts("[C;R](=O)O[C;R]")
AROMATIC_PATTERN = Chem.MolFromSmarts("[a]")

CHEBI_ACETYLENEDICARBOXYLATE = "CHEBI:15357"
CHEBI_BICARBONATE = "CHEBI:17544"
CHEBI_PHOSPHOENOLPYRUVATE = "CHEBI:58702"
CHEBI_PYRUVATE = "CHEBI:15361"
FREE_PHOSPHATE_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}
HYDROLYTIC_CYCLIC_ANHYDRIDE_EXCLUDED_IDS = {
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
}
OXALOACETATE_IDS = {"CHEBI:16452", "CHEBI:30744"}


class CarboxyLyase(Lyase):
    """carboxy-lyase

    Examples:
    - Pyruvate decarboxylase: pyruvate → acetaldehyde + CO2
    - Amino acid decarboxylases: histidine → histamine + CO2
    - Ribulose bisphosphate carboxylase (RuBisCO): can work in reverse
    """

    GO_ID = "GO:0016831"  # carboxy-lyase activity
    EC_NUMBER_PREFIX = "4.1.1.-"

    # Define patterns using DSL
    PATTERNS: list[Reaction] = [
        # Simple decarboxylation: substrate → product + CO2
        var("substrate") >> var("product") + p(co2) + optional(h_plus),
        # With multiple products: substrate → product1 + product2 + CO2
        var("substrate")
        >> var("product1") + var("product2") + p(co2) + optional(h_plus),
        # With cofactor: substrate + cofactor → product + CO2 + modified_cofactor
        var("substrate") + var("cofactor")
        >> var("product") + p(co2) + var("modified_cofactor") + optional(h_plus),
        # Multiple substrates: substrate1 + substrate2 → product + CO2
        var("substrate1") + var("substrate2")
        >> var("product") + p(co2) + optional(h_plus),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a decarboxylase using pattern matching.

        Strategy:
        1. Must be a lyase (parent class)
        2. Must produce CO2 (not consume it)
        3. Must involve fragmentation
        4. Try pattern matching for specific decarboxylation patterns
        """
        # Use RHEA label for pattern matching
        label_lower = reaction.label.lower() if reaction.label else ""

        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not carboxy-lyase chemistry",
            )

        # First check if it's a lyase
        parent_result = super().check_membership_impl(reaction)
        has_bicarbonate_decarboxylation = (
            self._has_phosphate_assisted_bicarbonate_release_signature(reaction)
        )
        has_acetylenedicarboxylate_decarboxylation = (
            self._has_acetylenedicarboxylate_hydrating_decarboxylation_signature(
                reaction
            )
        )
        has_hydrolytic_cyclic_anhydride_decarboxylation = (
            self._has_hydrolytic_cyclic_anhydride_decarboxylation_signature(reaction)
        )
        has_indole_phosphate_cyclodehydrating_decarboxylation = (
            self._has_indole_phosphate_cyclodehydrating_decarboxylation_signature(
                reaction
            )
        )
        has_rubisco_reverse_decarboxylation = (
            self._has_rubisco_reverse_decarboxylation_signature(reaction)
        )

        # Must produce CO2 (on RIGHT side only)
        co2_chebi = CHEBI_CO2
        has_co2_product = any(
            participant.chebi_id == co2_chebi
            for participant in reaction.right_participants
        )

        if not has_co2_product and not has_bicarbonate_decarboxylation:
            return ClassificationResult(
                is_member=False, explanation="No CO2 produced - not decarboxylation"
            )

        # Must NOT consume CO2 (it should be produced, not consumed)
        has_co2_reactant = any(
            participant.chebi_id == co2_chebi
            for participant in reaction.left_participants
        )

        if has_co2_reactant:
            return ClassificationResult(
                is_member=False,
                explanation="CO2 consumed rather than produced - likely carboxylation not decarboxylation",
            )

        if self._has_inorganic_carbon_decomposition(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Inorganic carbonate/cyanate decomposition - not organic carboxy-lyase chemistry",
            )

        # Exclude complex reactions that aren't simple decarboxylations

        # Exclude monooxygenase reactions (O2 + NAD(P)H involvement)
        has_oxygen = any(p.chebi_id == CHEBI_O2 for p in reaction.left_participants)
        has_nadh_or_nadph = any(
            p.chebi_id in [CHEBI_NADPH, CHEBI_NADH] for p in reaction.left_participants
        )

        if has_oxygen and has_nadh_or_nadph:
            return ClassificationResult(
                is_member=False,
                explanation="Monooxygenase reaction - not simple decarboxylation",
            )

        # Exclude oxidative decarboxylation with O2 alone
        # Pattern: substrate + O2 → products + CO2 (tryptophan oxygenase, etc.)
        if has_oxygen:
            return ClassificationResult(
                is_member=False,
                explanation="Oxidative decarboxylation using O2 - oxygenase not decarboxylase",
            )

        # Exclude oxidoreductases (cytochrome-coupled reactions)
        # Pattern: substrate + cytochrome → products + CO2 + reduced cytochrome
        cytochrome_patterns = [
            "cytochrome",
            "electron-transfer flavoprotein",
            "ferricytochrome",
            "ferrocytochrome",
        ]
        has_cytochrome = any(pat in label_lower for pat in cytochrome_patterns)
        if has_cytochrome:
            return ClassificationResult(
                is_member=False,
                explanation="Electron-transfer-coupled oxidoreductase - not decarboxylase",
            )

        # Exclude formate oxidation (formate dehydrogenase)
        CHEBI_FORMATE = "CHEBI:15740"
        has_formate_reactant = any(
            p.chebi_id == CHEBI_FORMATE for p in reaction.left_participants
        )
        if has_formate_reactant:
            return ClassificationResult(
                is_member=False,
                explanation="Formate oxidation - oxidoreductase not decarboxylase",
            )

        # Exclude fatty acid/polyketide synthase (malonyl-ACP condensation)
        acp_patterns = ["[acp]", "malonyl-acp", "acyl-[acp]", "acyl carrier protein"]
        has_acp = any(pat in label_lower for pat in acp_patterns)
        if has_acp:
            return ClassificationResult(
                is_member=False,
                explanation="ACP-dependent condensation - fatty acid synthase not decarboxylase",
            )

        # Exclude dehydratase reactions that also release CO2
        # True decarboxylases: substrate → product + CO2
        # Dehydratases: substrate → product + CO2 + H2O (water elimination + CO2)
        has_water_product = any(
            p.chebi_id == CHEBI_H2O for p in reaction.right_participants
        )
        if (
            has_water_product
            and not has_indole_phosphate_cyclodehydrating_decarboxylation
            and not has_rubisco_reverse_decarboxylation
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Dehydratase with CO2 release - not simple decarboxylase",
            )

        has_direct_decarboxylation = self._has_direct_decarboxylation_signature(
            reaction
        )
        has_glyoxylate_carboligase = self._has_glyoxylate_carboligase_signature(
            reaction
        )
        if (
            not parent_result.is_member
            and not has_direct_decarboxylation
            and not has_glyoxylate_carboligase
            and not has_bicarbonate_decarboxylation
            and not has_acetylenedicarboxylate_decarboxylation
            and not has_hydrolytic_cyclic_anhydride_decarboxylation
            and not has_indole_phosphate_cyclodehydrating_decarboxylation
            and not has_rubisco_reverse_decarboxylation
        ):
            return ClassificationResult(
                is_member=False, explanation=f"Not a lyase: {parent_result.explanation}"
            )

        diff = ReactionDiff(reaction)

        # Must involve fragmentation (molecule breaks apart releasing CO2)
        if not diff.is_fragmentation:
            # Sometimes molecule counts balance if a cofactor is involved
            if diff.n_product_molecules == diff.n_reactant_molecules:
                # Check if pattern matches with cofactor
                match = match_patterns(reaction, self.PATTERNS[2:3], strict=False)
                if (
                    not match.matched
                    and not has_direct_decarboxylation
                    and not has_glyoxylate_carboligase
                    and not has_bicarbonate_decarboxylation
                    and not has_acetylenedicarboxylate_decarboxylation
                    and not has_hydrolytic_cyclic_anhydride_decarboxylation
                    and not has_indole_phosphate_cyclodehydrating_decarboxylation
                    and not has_rubisco_reverse_decarboxylation
                ):
                    return ClassificationResult(
                        is_member=False,
                        explanation="No fragmentation - not typical decarboxylation",
                    )
            else:
                return ClassificationResult(
                    is_member=False,
                    explanation="No fragmentation - not typical decarboxylation",
                )

        # Try to match patterns
        match = match_patterns(reaction, self.PATTERNS, strict=False)

        # Calculate how many fragments are produced
        fragments_produced = diff.n_product_molecules - diff.n_reactant_molecules

        # Build explanation
        extra_info = []

        if fragments_produced == 1:
            extra_info.append("classic 1→2 decarboxylation")
        elif fragments_produced > 1:
            extra_info.append(
                f"multiple fragments ({diff.n_reactant_molecules}→{diff.n_product_molecules})"
            )
        if has_glyoxylate_carboligase:
            extra_info.append("glyoxylate carboligase condensation")
        if has_bicarbonate_decarboxylation:
            extra_info.append("phosphate-assisted bicarbonate release")
        if has_acetylenedicarboxylate_decarboxylation:
            extra_info.append("acetylenedicarboxylate hydrating decarboxylation")
        if has_hydrolytic_cyclic_anhydride_decarboxylation:
            extra_info.append("hydrolytic cyclic anhydride decarboxylation")
        if has_indole_phosphate_cyclodehydrating_decarboxylation:
            extra_info.append("indole-phosphate cyclodehydrating decarboxylation")
        if has_rubisco_reverse_decarboxylation:
            extra_info.append("RuBisCO reverse decarboxylation")

        # Check for specific substrates
        known_decarboxylation_substrates = {
            "CHEBI:15361": "pyruvate",
            "CHEBI:27432": "histidine",
            "CHEBI:16810": "2-oxoglutarate",
            "CHEBI:30031": "succinate",
            "CHEBI:16452": "oxaloacetate",
            "CHEBI:30744": "oxaloacetate",
        }

        for participant in reaction.left_participants:
            if participant.chebi_id in known_decarboxylation_substrates:
                extra_info.append(
                    f"{known_decarboxylation_substrates[participant.chebi_id]} substrate"
                )
                break
            # SMARTS-based carboxylic acid detection (structural)
            elif participant.is_carboxylic_acid():
                extra_info.append("carboxyl-containing substrate")
                break

        # Label-based fallback for carboxyl-containing substrates
        if not extra_info and any(
            term in label_lower
            for term in ["carboxyl", "carboxylic", "amino acid", "keto acid"]
        ):
            extra_info.append("carboxyl-containing substrate")

        explanation = "Decarboxylase: CO2 elimination"
        if has_bicarbonate_decarboxylation:
            explanation = "Decarboxylase: bicarbonate release"
        if extra_info:
            explanation += f", {'/'.join(extra_info)}"

        if match.matched:
            explanation += " [pattern matched]"

        return ClassificationResult(is_member=True, explanation=explanation)

    @classmethod
    def _has_direct_decarboxylation_signature(cls, reaction: Reaction) -> bool:
        """Detect simple one-substrate carboxyl loss to one product plus CO2."""
        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H_PLUS}
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return False
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_O2
            for participant in reaction.left_participants
        ):
            return False
        return cls._has_organic_carboxyl_group(left_core[0])

    @classmethod
    def _has_glyoxylate_carboligase_signature(cls, reaction: Reaction) -> bool:
        """Detect two glyoxylates condensing with CO2 release."""
        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H_PLUS}
        ]
        if len(left_core) != 2 or len(right_core) != 1:
            return False
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_O2
            for participant in reaction.left_participants
        ):
            return False
        return all(
            cls._is_glyoxylate_like(participant) for participant in left_core
        ) and (cls._is_tartronate_semialdehyde_like(right_core[0]))

    @classmethod
    def _has_phosphate_assisted_bicarbonate_release_signature(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect oxaloacetate + phosphate to PEP + bicarbonate."""
        if any(
            participant.chebi_id in {CHEBI_H2O, CHEBI_O2, CHEBI_NADH, CHEBI_NADPH}
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        return (
            len(left_core) == 2
            and len(right_core) == 2
            and any(cls._is_oxaloacetate_like(participant) for participant in left_core)
            and any(
                cls._is_free_phosphate_like(participant) for participant in left_core
            )
            and any(
                cls._is_phosphoenolpyruvate_like(participant)
                for participant in right_core
            )
            and any(cls._is_bicarbonate_like(participant) for participant in right_core)
        )

    @classmethod
    def _has_acetylenedicarboxylate_hydrating_decarboxylation_signature(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect acetylenedicarboxylate hydration/decarboxylation to pyruvate."""
        if any(
            participant.chebi_id in {CHEBI_O2, CHEBI_NADH, CHEBI_NADPH}
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H_PLUS}
        ]
        return (
            len(left_core) == 2
            and len(right_core) == 1
            and any(participant.chebi_id == CHEBI_H2O for participant in left_core)
            and any(
                participant.chebi_id == CHEBI_CO2
                for participant in reaction.right_participants
            )
            and any(
                cls._is_acetylenedicarboxylate_like(participant)
                for participant in left_core
            )
            and cls._is_pyruvate_like(right_core[0])
        )

    @classmethod
    def _has_hydrolytic_cyclic_anhydride_decarboxylation_signature(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect water-assisted cyclic anhydride opening with CO2 release."""
        if any(
            participant.chebi_id in HYDROLYTIC_CYCLIC_ANHYDRIDE_EXCLUDED_IDS
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS, CHEBI_H2O}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H_PLUS}
        ]
        return (
            len(left_core) == 1
            and len(right_core) == 1
            and any(
                participant.chebi_id == CHEBI_H2O
                for participant in reaction.left_participants
            )
            and any(
                participant.chebi_id == CHEBI_CO2
                for participant in reaction.right_participants
            )
            and cls._is_cyclic_anhydride_decarboxylation_substrate(left_core[0])
            and cls._is_hydrolytic_anhydride_decarboxylation_product(
                right_core[0],
                left_core[0],
            )
        )

    @classmethod
    def _has_indole_phosphate_cyclodehydrating_decarboxylation_signature(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect anthranilate-ribulose phosphate cyclodehydrating decarboxylation."""
        if any(
            participant.chebi_id in HYDROLYTIC_CYCLIC_ANHYDRIDE_EXCLUDED_IDS
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return False

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H2O, CHEBI_H_PLUS}
        ]
        return (
            len(left_core) == 1
            and len(right_core) == 1
            and any(
                participant.chebi_id == CHEBI_H2O
                for participant in reaction.right_participants
            )
            and any(
                participant.chebi_id == CHEBI_CO2
                for participant in reaction.right_participants
            )
            and cls._is_anthranilate_ribulose_phosphate_like(left_core[0])
            and cls._is_indole_glycerol_phosphate_like(right_core[0], left_core[0])
        )

    @classmethod
    def _has_rubisco_reverse_decarboxylation_signature(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect RuBisCO reverse direction to ribulose bisphosphate plus CO2."""
        if any(
            participant.chebi_id in HYDROLYTIC_CYCLIC_ANHYDRIDE_EXCLUDED_IDS
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return False

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_CO2, CHEBI_H2O, CHEBI_H_PLUS}
        ]
        return (
            len(left_core) == 2
            and len(right_core) == 1
            and any(
                participant.chebi_id == CHEBI_H2O
                for participant in reaction.right_participants
            )
            and any(
                participant.chebi_id == CHEBI_CO2
                for participant in reaction.right_participants
            )
            and all(
                cls._is_phosphoglycerate_like(participant) for participant in left_core
            )
            and cls._is_ribulose_bisphosphate_like(right_core[0])
        )

    @classmethod
    def _has_inorganic_carbon_decomposition(cls, reaction: Reaction) -> bool:
        """Detect inorganic carbonate/cyanate decomposition rather than lyase action."""
        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H_PLUS}
        ]
        carboxyl_like = [
            participant for participant in left_core if participant.is_carboxylic_acid()
        ]
        return bool(carboxyl_like) and not any(
            cls._has_organic_carboxyl_group(participant)
            for participant in carboxyl_like
        )

    @classmethod
    def _has_organic_carboxyl_group(cls, participant) -> bool:
        """Require a carboxyl group attached to an organic carbon skeleton."""
        return participant.is_carboxylic_acid() and cls._has_carbon_carbon_bond(
            participant
        )

    @staticmethod
    def _has_carbon_carbon_bond(participant) -> bool:
        """Return true if the structure has at least one C-C bond."""
        mol = participant.get_mol()
        if mol is None:
            return False
        return any(
            bond.GetBeginAtom().GetAtomicNum() == 6
            and bond.GetEndAtom().GetAtomicNum() == 6
            for bond in mol.GetBonds()
        )

    @classmethod
    def _is_glyoxylate_like(cls, participant) -> bool:
        """Return true for glyoxylate by small oxocarboxylate shape."""
        return (
            cls._atom_count(participant, 6) == 2
            and cls._atom_count(participant, 8) == 3
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 2
        )

    @classmethod
    def _is_tartronate_semialdehyde_like(cls, participant) -> bool:
        """Return true for the C3 hydroxy-oxo acid carboligase product."""
        return (
            cls._atom_count(participant, 6) == 3
            and cls._atom_count(participant, 8) == 4
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 2
        )

    @classmethod
    def _is_oxaloacetate_like(cls, participant) -> bool:
        """Return true for oxaloacetate by identifier or oxodicarboxylate shape."""
        return participant.chebi_id in OXALOACETATE_IDS or (
            cls._atom_count(participant, 6) == 4
            and cls._atom_count(participant, 8) == 5
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 2
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 3
        )

    @classmethod
    def _is_phosphoenolpyruvate_like(cls, participant) -> bool:
        """Return true for phosphoenolpyruvate by identifier or enol phosphate shape."""
        return participant.chebi_id == CHEBI_PHOSPHOENOLPYRUVATE or (
            cls._atom_count(participant, 6) == 3
            and cls._atom_count(participant, 8) == 6
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 1
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, ALKENE_PATTERN) >= 1
        )

    @classmethod
    def _is_free_phosphate_like(cls, participant) -> bool:
        """Return true for free phosphate participants."""
        return participant.chebi_id in FREE_PHOSPHATE_IDS or (
            cls._atom_count(participant, 6) == 0
            and cls._atom_count(participant, 8) == 4
            and cls._atom_count(participant, 15) == 1
        )

    @classmethod
    def _is_bicarbonate_like(cls, participant) -> bool:
        """Return true for hydrogencarbonate/bicarbonate."""
        return participant.chebi_id == CHEBI_BICARBONATE or (
            cls._atom_count(participant, 6) == 1
            and cls._atom_count(participant, 8) == 3
            and cls._atom_count(participant, 15) == 0
            and not cls._has_carbon_carbon_bond(participant)
        )

    @classmethod
    def _is_acetylenedicarboxylate_like(cls, participant) -> bool:
        """Return true for acetylenedicarboxylate by identifier or shape."""
        return participant.chebi_id == CHEBI_ACETYLENEDICARBOXYLATE or (
            cls._atom_count(participant, 6) == 4
            and cls._atom_count(participant, 8) == 4
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 2
            and cls._pattern_count(participant, ALKYNE_PATTERN) == 1
        )

    @classmethod
    def _is_cyclic_anhydride_decarboxylation_substrate(cls, participant) -> bool:
        """Return true for an organic cyclic anhydride/ester substrate."""
        return (
            cls._atom_count(participant, 6) >= 5
            and cls._atom_count(participant, 8) >= 4
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 0
            and cls._pattern_count(participant, ANHYDRIDE_PATTERN) >= 1
            and cls._pattern_count(participant, CYCLIC_ESTER_PATTERN) >= 1
        )

    @classmethod
    def _is_hydrolytic_anhydride_decarboxylation_product(
        cls,
        product,
        substrate,
    ) -> bool:
        """Return true for the opened carboxylate product of CO2 loss."""
        return (
            cls._atom_count(product, 6) == cls._atom_count(substrate, 6) - 1
            and cls._atom_count(product, 8) == cls._atom_count(substrate, 8) - 1
            and cls._atom_count(product, 7) == 0
            and cls._atom_count(product, 15) == 0
            and cls._atom_count(product, 16) == 0
            and cls._pattern_count(product, CARBOXYL_PATTERN) >= 1
        )

    @classmethod
    def _is_anthranilate_ribulose_phosphate_like(cls, participant) -> bool:
        """Return true for carboxyphenylamino deoxyribulose phosphate."""
        return (
            cls._atom_count(participant, 6) >= 10
            and cls._atom_count(participant, 8) >= 7
            and cls._atom_count(participant, 7) == 1
            and cls._atom_count(participant, 15) == 1
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 2
            and cls._pattern_count(participant, AROMATIC_PATTERN) >= 6
        )

    @classmethod
    def _is_indole_glycerol_phosphate_like(cls, product, substrate) -> bool:
        """Return true for the indole-glycerol phosphate cyclization product."""
        return (
            cls._atom_count(product, 6) == cls._atom_count(substrate, 6) - 1
            and cls._atom_count(product, 8) == cls._atom_count(substrate, 8) - 3
            and cls._atom_count(product, 7) == cls._atom_count(substrate, 7)
            and cls._atom_count(product, 15) == cls._atom_count(substrate, 15)
            and cls._atom_count(product, 16) == 0
            and cls._pattern_count(product, CARBOXYL_PATTERN) == 0
            and cls._pattern_count(product, AROMATIC_PATTERN) >= 8
        )

    @classmethod
    def _is_phosphoglycerate_like(cls, participant) -> bool:
        """Return true for a three-carbon phosphoglycerate substrate."""
        return (
            cls._atom_count(participant, 6) == 3
            and cls._atom_count(participant, 8) == 7
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 1
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 1
        )

    @classmethod
    def _is_ribulose_bisphosphate_like(cls, participant) -> bool:
        """Return true for ribulose 1,5-bisphosphate product shape."""
        return (
            cls._atom_count(participant, 6) == 5
            and cls._atom_count(participant, 8) == 11
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 2
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 0
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 1
        )

    @classmethod
    def _is_pyruvate_like(cls, participant) -> bool:
        """Return true for pyruvate by identifier or oxocarboxylate shape."""
        return participant.chebi_id == CHEBI_PYRUVATE or (
            cls._atom_count(participant, 6) == 3
            and cls._atom_count(participant, 8) == 3
            and cls._atom_count(participant, 7) == 0
            and cls._atom_count(participant, 15) == 0
            and cls._atom_count(participant, 16) == 0
            and cls._pattern_count(participant, CARBOXYL_PATTERN) == 1
            and cls._pattern_count(participant, CARBONYL_PATTERN) >= 2
        )

    @staticmethod
    def _atom_count(participant, atomic_number: int) -> int:
        """Count atoms of one element in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)

    @staticmethod
    def _pattern_count(participant, pattern: Chem.Mol | None) -> int:
        """Count SMARTS matches in a participant."""
        mol = participant.get_mol()
        if mol is None or pattern is None:
            return 0
        return len(mol.GetSubstructMatches(pattern))
