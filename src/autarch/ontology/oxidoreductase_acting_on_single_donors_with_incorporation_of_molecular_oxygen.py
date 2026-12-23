"""Dioxygenase reaction classification.

EC 1.13: Oxidoreductases acting on single donors with incorporation of O2.
Dioxygenases incorporate both atoms of molecular oxygen into substrates.

Patterns:

- Substrate + O2 → Product (with both O atoms incorporated)
- Ring-cleaving dioxygenases: catechol + O2 → muconate
- Lipoxygenases: fatty acid + O2 → hydroperoxide
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.arachidonate_5_lipoxygenase_activity import (
    Arachidonate5LipoxygenaseActivity,
)
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.molecules import (
    CHEBI_O2,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_CO2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
)


class OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygen(
    Oxidoreductase
):
    """oxidoreductase acting on single donors with incorporation of molecular oxygen

    EC 1.13.x.x includes:
    - Catechol dioxygenases (ring cleavage)
    - Lipoxygenases (fatty acid oxidation)
    - Alpha-ketoglutarate-dependent dioxygenases
    - Aromatic ring dioxygenases

    Examples:
    - Catechol + O2 → muconate
    - Arachidonate + O2 → hydroperoxyeicosatetraenoate
    """

    GO_ID = (
        "GO:0016701"  # oxidoreductase, acting on single donors with O2 incorporation
    )
    EC_NUMBER_PREFIX = "1.13.-.-"
    EXTERNAL_OXYGENASE_DONOR_CHEBIS = {
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
    }
    EXTERNAL_OXYGENASE_DONOR_MARKERS = (
        "nadh",
        "nadph",
        "tetrahydrobiopterin",
        "hemoprotein reductase",
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a dioxygenase.

        Strategy:
        1. Must use O2 as substrate
        2. Must NOT produce H2O2 (that would be oxidase, EC 1.1.3)
        3. Look for characteristic ring cleavage or hydroperoxide products
        """
        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        arachidonate_result = Arachidonate5LipoxygenaseActivity().check_membership(
            reaction
        )
        if arachidonate_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Single-donor molecular-oxygen parent via "
                    "Arachidonate5LipoxygenaseActivity: "
                    f"{arachidonate_result.explanation}"
                ),
            )

        # Must use O2 as substrate (ChEBI ID primary)
        has_o2 = any(p.chebi_id == CHEBI_O2 for p in reaction.left_participants) or any(
            x in substrate_str for x in ["dioxygen", "oxygen", " o2"]
        )

        if not has_o2:
            return ClassificationResult(is_member=False, explanation="No O2 substrate")

        # Dioxygenases do NOT produce H2O2 (oxidases do)
        produces_h2o2 = any(
            p.chebi_id == CHEBI_H2O2 for p in reaction.right_participants
        ) or ("peroxide" in product_str and "hydroperoxy" not in product_str)

        if produces_h2o2:
            return ClassificationResult(
                is_member=False, explanation="Produces H2O2 - oxidase, not dioxygenase"
            )

        for child in self._child_classifiers():
            child_result = child.check_membership(reaction)
            if child_result.is_member:
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        "Single-donor molecular-oxygen parent via "
                        f"{child.__class__.__name__}: {child_result.explanation}"
                    ),
                )

        if self._has_external_oxygenase_donor(reaction, label_lower):
            return ClassificationResult(
                is_member=False,
                explanation="External reductant/cofactor indicates paired-donor oxygenation",
            )

        # Monooxygenases produce H2O (one O into substrate, one to H2O)
        # But some dioxygenases also produce H2O with CO2
        produces_h2o = any(p.chebi_id == CHEBI_H2O for p in reaction.right_participants)

        produces_co2 = any(p.chebi_id == CHEBI_CO2 for p in reaction.right_participants)

        # Check for characteristic dioxygenase products

        # Ring cleavage products (muconate, semialdehyde)
        ring_cleavage_patterns = [
            "muconate",
            "muconic",
            "semialdehyde",
            "2-hydroxymuconate",
            "carboxymuconate",
        ]

        has_ring_cleavage = any(rcp in product_str for rcp in ring_cleavage_patterns)

        # Hydroperoxide products (lipoxygenase)
        has_hydroperoxide = (
            "hydroperoxy" in product_str or "hydroperoxide" in product_str
        )

        # Characteristic dioxygenase substrates
        dioxygenase_substrates = [
            "catechol",
            "protocatechuate",
            "gentisate",
            "homogentisate",
            "hydroxybenzoate",
            "dihydroxybenzoate",
            "tryptophan",
            "indole",
            "arachidonate",
            "linolenate",
            "linoleate",
            "eicosatetraenoate",
        ]

        has_dioxygenase_substrate = any(
            ds in substrate_str for ds in dioxygenase_substrates
        )

        # Ring cleavage dioxygenase
        if has_ring_cleavage:
            return ClassificationResult(
                is_member=True, explanation="Dioxygenase: aromatic ring cleavage"
            )

        # Lipoxygenase (fatty acid + O2 → hydroperoxide)
        if has_hydroperoxide:
            return ClassificationResult(
                is_member=True,
                explanation="Dioxygenase: lipoxygenase (hydroperoxide formation)",
            )

        # Characteristic substrate with O2
        if has_dioxygenase_substrate and not produces_h2o2:
            # Exclude if produces H2O without CO2 (likely monooxygenase)
            if produces_h2o and not produces_co2:
                return ClassificationResult(
                    is_member=False,
                    explanation="Produces H2O only - likely monooxygenase",
                )

            return ClassificationResult(
                is_member=True, explanation="Dioxygenase: O2 incorporation"
            )

        # Oxidative decarboxylation with O2 (some dioxygenases release CO2)
        if produces_co2 and has_o2:
            # Check for alpha-ketoglutarate dependent pattern
            has_oxoglutarate = "oxoglutarate" in label_lower

            if has_oxoglutarate:
                return ClassificationResult(
                    is_member=False,
                    explanation="Alpha-ketoglutarate dependent - likely EC 1.14",
                )

            # Simple O2 + substrate → products + CO2 pattern
            if not produces_h2o:
                return ClassificationResult(
                    is_member=True, explanation="Dioxygenase: oxidative decarboxylation"
                )

        return ClassificationResult(
            is_member=False, explanation="No dioxygenase pattern"
        )

    def _child_classifiers(self) -> list[Oxidoreductase]:
        """Return child classifiers that give parent-level chemical evidence."""
        from autarch.ontology.oxidoreductase_acting_on_single_donors_with_incorporation_of_molecular_oxygen_incorporation_of_one_atom_of_oxygen_internal_monooxygenases_or_internal_mixed_function_oxidases import (  # noqa: E501
            OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases,
        )
        from autarch.ontology.oxidoreductase_acting_on_single_donors_with_incorporation_of_molecular_oxygen_incorporation_of_two_atoms_of_oxygen import (  # noqa: E501
            OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfTwoAtomsOfOxygen,
        )

        return [
            OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfTwoAtomsOfOxygen(),
            OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases(),
        ]

    def _has_external_oxygenase_donor(
        self,
        reaction: Reaction,
        label_lower: str,
    ) -> bool:
        """Check for external reductants handled by paired-donor oxygenase classes."""
        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        return bool(chebis & self.EXTERNAL_OXYGENASE_DONOR_CHEBIS) or any(
            marker in label_lower for marker in self.EXTERNAL_OXYGENASE_DONOR_MARKERS
        )
