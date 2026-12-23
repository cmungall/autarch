"""CH-NH Oxidoreductase reaction classification.

EC 1.5: Oxidoreductases acting on the CH-NH group of donors.
These enzymes catalyze oxidation of secondary amines (C-NH-C) or primary amines
attached to secondary carbons.

Pattern: R-NH-R' + acceptor → R=N-R' + reduced acceptor
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.molecules import (
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
    CHEBI_H2O2,
    CHEBI_H2O,
)

CHEBI_FMN = "CHEBI:58210"
CHEBI_FADH2_ALT = "CHEBI:58307"
CHEBI_2_OXOGLUTARATE = "CHEBI:16810"
CHEBI_SUCCINATE = "CHEBI:15741"
CHEBI_FERREDOXIN_OXIDIZED = "CHEBI:33737"
CHEBI_FERREDOXIN_REDUCED = "CHEBI:33738"
CHEBI_GLUTATHIONE = "CHEBI:131728"
CHEBI_GLUTATHIONE_DISULFIDE = "CHEBI:58297"

# Common CH-NH oxidoreductase substrates
CHEBI_PROLINE = "CHEBI:26271"
CHEBI_SARCOSINE = "CHEBI:15611"
CHEBI_GLYCINE_BETAINE = "CHEBI:17750"
CHEBI_DIMETHYLGLYCINE = "CHEBI:17724"
CHEBI_TETRAHYDROFOLATE = "CHEBI:57453"

# Products characteristic of CH-NH oxidation
CHEBI_PYRROLINE_CARBOXYLATE = "CHEBI:17388"  # From proline
CHEBI_FORMALDEHYDE = "CHEBI:16842"


class OxidoreductaseActingOnTheCHNHGroupOfDonors(Oxidoreductase):
    """oxidoreductase acting on the CH-NH group of donors

    EC 1.5.x.x includes:
    - Proline dehydrogenase (proline → pyrroline-5-carboxylate)
    - Sarcosine dehydrogenase (sarcosine → glycine + formaldehyde)
    - Dimethylglycine dehydrogenase
    - Methylenetetrahydrofolate reductase
    - Dihydrofolate reductase (dihydrofolate → tetrahydrofolate)

    Examples:
    - L-proline + acceptor → 1-pyrroline-5-carboxylate + reduced acceptor
    - Sarcosine + FAD → glycine + formaldehyde + FADH2
    """

    GO_ID = "GO:0016645"  # oxidoreductase activity, acting on the CH-NH group
    EC_NUMBER_PREFIX = "1.5.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a CH-NH oxidoreductase.

        Strategy:
        1. Must be an oxidoreductase (have redox cofactor)
        2. Look for characteristic CH-NH substrates/products
        3. Exclude CH-NH2 oxidoreductases (EC 1.4) by product patterns
        """
        if not self._has_redox_conversion(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="No redox cofactor conversion - not CH-NH oxidoreductase",
            )

        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""

        # Get substrates (left side of equation) from label
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        # Look for characteristic CH-NH substrates
        # These are secondary amines or compounds with C-NH-C bonds
        chnh_substrate_patterns = [
            "proline",
            "pyrroline",
            "pyrrolidine",
            "piperidine",
            "sarcosine",
            "dimethylglycine",
            "betaine",
            "dihydrofolate",
            "tetrahydrofolate",
            "methylenetetrahydro",
            "formyltetrahydro",
            "methenyltetrahydro",
            "trimethylamine",
            "dimethylamine",
            "methylamine",
            "saccharopin",
            "pipecol",
            "pyrimidine",
            "imidazole",
            "histidine",
            "spermidine",
            "spermine",
            "putrescine",
            "aminomethyl",
            "nicotine",
            "nicotinium",
            "nornicotine",
            "anatabine",
            "-hydroxynicotine",
            "-hydroxynicotinium",
            "berberine",
            "reticuline",
            "canadine",
            "dihydrovomilenine",
            "dihydrosanguinarine",
            "ephedrine",
            "nopaline",
            "lysopine",
            "alanopine",
            "octopine",
            "tauropine",
            "strombine",
            "iminodipropanoate",
            "carboxymethyl",
            "carboxyethyl",
            "pteridine",
            "biopterin",
            "pyrimido",
            "riboflavin",
            "fmnh2",
        ]

        has_chnh_substrate = any(
            pat in substrate_str for pat in chnh_substrate_patterns
        )

        # Check for formaldehyde production (common in CH-NH oxidation of N-methyl compounds)
        # Primary: ChEBI ID; Fallback: label pattern
        has_formaldehyde = (
            any(p.chebi_id == CHEBI_FORMALDEHYDE for p in reaction.right_participants)
            or "formaldehyde" in product_str
        )

        # EC 1.4 amino acid oxidoreductases typically convert R-CH(NH2)-COOH to R-C(=O)-COOH
        # We want to exclude these (check in full label)
        amino_acid_dehydrogenase_patterns = [
            "glutamate dehydrogen",
            "alanine dehydrogen",
            "aspartate dehydrogen",
            "leucine dehydrogen",
            "valine dehydrogen",
            "amino acid dehydrogen",
        ]

        if any(pat in label_lower for pat in amino_acid_dehydrogenase_patterns):
            return ClassificationResult(
                is_member=False,
                explanation="Amino acid dehydrogenase (EC 1.4) - not CH-NH group",
            )

        # Exclude transaminases/aminotransferases (EC 2.6) - they transfer NH2, not oxidize CH-NH
        if "transaminase" in label_lower:
            return ClassificationResult(
                is_member=False, explanation="Transaminase - not CH-NH oxidoreductase"
            )

        # Exclude monooxygenases (EC 1.14) - they hydroxylate using O2
        # Pattern: substrate + O2 + reductant → hydroxylated-substrate + H2O
        # Primary: ChEBI ID; Fallback: label pattern
        has_o2 = any(p.chebi_id == CHEBI_O2 for p in reaction.left_participants) or any(
            x in substrate_str for x in ["dioxygen", "oxygen", " o2"]
        )

        # Monooxygenases produce H2O alongside hydroxylated product
        produces_water = any(
            p.chebi_id == CHEBI_H2O for p in reaction.right_participants
        )
        produces_hydrogen_peroxide = (
            any(p.chebi_id == CHEBI_H2O2 for p in reaction.right_participants)
            or "h2o2" in product_str
        )

        # Check for hydroxylated product pattern (in label)
        has_hydroxylated_product = "hydroxy" in product_str or "-oh" in product_str

        # Monooxygenase pattern: O2 consumed, water produced, product hydroxylated
        has_oxidized_nicotinamide_left = any(
            p.chebi_id in {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
            for p in reaction.left_participants
        )
        has_reduced_nicotinamide_right = any(
            p.chebi_id in {CHEBI_NADH, CHEBI_NADPH} for p in reaction.right_participants
        )
        has_reduced_nicotinamide_left = any(
            p.chebi_id in {CHEBI_NADH, CHEBI_NADPH} for p in reaction.left_participants
        )
        has_oxidized_nicotinamide_right = any(
            p.chebi_id in {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
            for p in reaction.right_participants
        )
        has_nicotinamide_pair = (
            has_oxidized_nicotinamide_left and has_reduced_nicotinamide_right
        ) or (has_reduced_nicotinamide_left and has_oxidized_nicotinamide_right)
        has_reduced_flavin_left = any(
            p.chebi_id in {CHEBI_FADH2, CHEBI_FADH2_ALT}
            for p in reaction.left_participants
        )
        has_oxidized_flavin_right = any(
            p.chebi_id in {CHEBI_FAD, CHEBI_FMN} for p in reaction.right_participants
        )
        if (
            has_o2
            and produces_water
            and (
                has_hydroxylated_product
                or (has_reduced_nicotinamide_left and has_oxidized_nicotinamide_right)
                or (has_reduced_flavin_left and has_oxidized_flavin_right)
            )
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Monooxygenase (EC 1.14) - not CH-NH oxidoreductase",
            )

        if self._has_2_oxoglutarate_oxygenase_context(
            reaction, substrate_str, product_str
        ):
            return ClassificationResult(
                is_member=False,
                explanation="2-oxoglutarate oxygenase context - not CH-NH oxidoreductase",
            )

        if "aldehyde" in substrate_str and any(
            p.chebi_id == CHEBI_H2O for p in reaction.left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Aldehyde oxidation context - not CH-NH oxidoreductase",
            )

        if (
            "hydroxy" in substrate_str
            and "proline" in substrate_str
            and "oxo" in product_str
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Hydroxy-proline alcohol oxidation - not CH-NH oxidoreductase",
            )

        if (
            has_o2
            and produces_hydrogen_peroxide
            and produces_water
            and "quinone" in product_str
        ):
            return ClassificationResult(
                is_member=False,
                explanation="O2-dependent quinone biosynthesis - not CH-NH oxidoreductase",
            )

        if (
            has_o2
            and produces_hydrogen_peroxide
            and any(
                alkaloid in substrate_str for alkaloid in ["reticuline", "canadine"]
            )
        ):
            return ClassificationResult(
                is_member=False,
                explanation="O2-dependent alkaloid coupling - not CH-NH oxidoreductase",
            )

        if self._has_free_ammonia_product(reaction, product_str):
            return ClassificationResult(
                is_member=False,
                explanation="Free ammonia production indicates CH-NH2/deamination chemistry",
            )

        if "dump" in substrate_str and "dtmp" in product_str:
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide methylation context - not CH-NH oxidoreductase",
            )

        if has_nicotinamide_pair and any(
            product in product_str for product in ["sepiapterin", "pyruvoyl"]
        ):
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P)-linked pterin side-chain oxidation - not CH-NH oxidoreductase",
            )

        # Match if we have characteristic CH-NH patterns
        if has_chnh_substrate:
            # Find which pattern matched for explanation
            matched_pattern = next(
                (pat for pat in chnh_substrate_patterns if pat in substrate_str),
                "secondary amine",
            )
            return ClassificationResult(
                is_member=True,
                explanation=f"CH-NH oxidoreductase: {matched_pattern} oxidation",
            )

        # Formaldehyde + specific N-methyl substrate patterns
        # (not formaldehyde alone, as that can come from S-chemistry)
        if has_formaldehyde:
            n_methyl_patterns = [
                "methylamine",
                "methylamino",
                "dimethyl",
                "trimethyl",
                "n-methyl",
                "n(6)-methyl",
            ]
            if any(pat in substrate_str for pat in n_methyl_patterns):
                return ClassificationResult(
                    is_member=True, explanation="CH-NH oxidoreductase: N-demethylation"
                )

        return ClassificationResult(
            is_member=False, explanation="No CH-NH oxidoreductase pattern"
        )

    @staticmethod
    def _has_redox_conversion(reaction: Reaction) -> bool:
        """Require a visible redox cofactor conversion."""
        left_ids = {participant.chebi_id for participant in reaction.left_participants}
        right_ids = {
            participant.chebi_id for participant in reaction.right_participants
        }
        nad_oxidized = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
        nad_reduced = {CHEBI_NADH, CHEBI_NADPH}
        flavin_oxidized = {CHEBI_FAD, CHEBI_FMN}
        flavin_reduced = {CHEBI_FADH2, CHEBI_FADH2_ALT}
        ferredoxin_oxidized = {CHEBI_FERREDOXIN_OXIDIZED}
        ferredoxin_reduced = {CHEBI_FERREDOXIN_REDUCED}
        has_nad_pair = (
            bool(left_ids & nad_oxidized) and bool(right_ids & nad_reduced)
        ) or (bool(left_ids & nad_reduced) and bool(right_ids & nad_oxidized))
        has_flavin_pair = (
            bool(left_ids & flavin_oxidized) and bool(right_ids & flavin_reduced)
        ) or (bool(left_ids & flavin_reduced) and bool(right_ids & flavin_oxidized))
        has_ferredoxin_pair = (
            bool(left_ids & ferredoxin_oxidized)
            and bool(right_ids & ferredoxin_reduced)
        ) or (
            bool(left_ids & ferredoxin_reduced)
            and bool(right_ids & ferredoxin_oxidized)
        )
        has_oxygen_pair = CHEBI_O2 in left_ids and CHEBI_H2O2 in right_ids
        left_glutathione = sum(
            max(participant.count, 1)
            for participant in reaction.left_participants
            if participant.chebi_id == CHEBI_GLUTATHIONE
        )
        right_glutathione = sum(
            max(participant.count, 1)
            for participant in reaction.right_participants
            if participant.chebi_id == CHEBI_GLUTATHIONE
        )
        has_glutathione_disulfide_pair = (
            CHEBI_GLUTATHIONE_DISULFIDE in left_ids and right_glutathione >= 2
        ) or (CHEBI_GLUTATHIONE_DISULFIDE in right_ids and left_glutathione >= 2)
        return (
            has_nad_pair
            or has_flavin_pair
            or has_ferredoxin_pair
            or has_oxygen_pair
            or has_glutathione_disulfide_pair
        )

    @staticmethod
    def _has_2_oxoglutarate_oxygenase_context(
        reaction: Reaction,
        substrate_str: str,
        product_str: str,
    ) -> bool:
        """Detect 2-oxoglutarate/succinate oxygenase chemistry."""
        has_2_oxoglutarate = (
            any(p.chebi_id == CHEBI_2_OXOGLUTARATE for p in reaction.left_participants)
            or "2-oxoglutarate" in substrate_str
        )
        has_succinate = (
            any(p.chebi_id == CHEBI_SUCCINATE for p in reaction.right_participants)
            or "succinate" in product_str
        )
        return has_2_oxoglutarate and has_succinate

    @staticmethod
    def _has_free_ammonia_product(reaction: Reaction, product_str: str) -> bool:
        """Detect free ammonia/ammonium products."""
        return any(
            p.chebi_id in {CHEBI_NH3, CHEBI_NH4} for p in reaction.right_participants
        ) or any(marker in product_str for marker in ["nh3", "nh4", "ammonia"])
