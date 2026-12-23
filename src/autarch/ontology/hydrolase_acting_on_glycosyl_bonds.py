"""Glycosidase reaction classification using pattern DSL.

Glycosidases are hydrolases that cleave glycosidic bonds in carbohydrates.
EC 3.2.x.x classification.

History
-------

## 2025-12-23

Added exclusions for non-glycosidase reactions that have sugar-like substrates:
- Deacetylase (acetate product)
- Lyases (pyruvate product)
- Asparaginase (aspartate product)

## 2025-12-22

Fixed false positives by excluding reactions that release:
- Sulfate (sulfatase, not glycosidase)
- Phosphate (phosphatase, not glycosidase)
- Fatty acids (esterase, not glycosidase)
These were matching because substrates contained sugar moieties but the
bond being hydrolyzed wasn't glycosidic.

Previously expanded sugar_indicators set with more ChEBI IDs found in RHEA database:
- N-acetyl-D-glucosamine (CHEBI:506227), beta-D-galactose (CHEBI:27667)
- L-fucose (CHEBI:18079), D-ribose (CHEBI:47013)
- N-acetylneuraminic acid (CHEBI:35418), glucuronic acid (CHEBI:4178)
- D-glucosamine (CHEBI:5417), D-galactosamine (CHEBI:27903)

## 2025-12-21

Reviewed for SMARTS conversion. Added Participant.is_glycoside() check for
structural glycosidic bond detection. ChEBI ID detection retained as primary
method since many glycosides share common sugar product ChEBIs.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.hydrolase_hydrolyzing_n_glycosyl_compounds import (
    HydrolaseHydrolyzingNGlycosylCompounds,
)
from autarch.pattern_dsl import var, optional, match_patterns
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_GDP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    h_plus,
    p,
    water,
)

CARBOHYDRATE_TEXT_MARKERS = (
    "apiofuranos",
    "arabinos",
    "fruct",
    "fucos",
    "galact",
    "glc",
    "glucos",
    "glycan",
    "glycos",
    "mann",
    "rhamn",
    "ribos",
    "sial",
    "vician",
    "xylos",
)

NAMED_GLYCOSIDIC_SUBSTRATE_MARKERS = (
    "glycosyl",
    "glucosyl",
    "glucuronosyl",
    "galactosyl",
    "mannosyl",
    "rhamnosyl",
    "arabinofuranosyl",
    "pyranuronosyl",
    "maltose",
    "trehalose",
    "gdp-alpha-d-glucose",
    "gdp-alpha-d-mannose",
    "udp-n,n'-diacetylbacillosamine",
    "glycyrrhizin",
    "quercitrin",
    "baicalin",
    "glcnac",
    "-d-man",
)

NAMED_GLYCOSIDIC_PRODUCT_MARKERS = (
    "glucose",
    "glucosamine",
    "glucuronate",
    "glucuronosyl",
    "rhamnopyranose",
    "mannose",
    "mannopyranose",
    "maltose",
    "trehalose",
    "arabinofuranose",
    "galactosamine",
    "galactosyl",
    "glcnac",
    "gdp",
    "udp",
)

NAMED_GLYCOSIDIC_BAD_LABEL_MARKERS = (
    "nad(+)",
    "nadh",
    "atp",
    "adp",
)

NAMED_GLYCOSIDIC_EXCLUDED_PRODUCT_MARKERS = (
    "sulfate",
    "acetate",
    "fatty acid",
    "pyruvate",
    "aspartate",
    "ammonia",
    "urea",
)

ALLOWED_PHOSPHO_SUGAR_PRODUCT_MARKERS = (
    "glucose 6-phosphate",
    "glucopyranose 6-phosphate",
)


def has_carbohydrate_text_evidence(label: str) -> bool:
    """Return true when a reaction label names a carbohydrate context."""
    return any(marker in label for marker in CARBOHYDRATE_TEXT_MARKERS)


def has_named_glycosidic_hydrolysis_label(label: str) -> bool:
    """Return true for label-evident glycosidic hydrolysis contexts."""
    if "=" not in label:
        return False

    substrate_str, product_str = (part.strip() for part in label.split("=", 1))
    full_label = substrate_str + product_str
    if "h2o" not in substrate_str:
        return False

    if any(marker in full_label for marker in NAMED_GLYCOSIDIC_BAD_LABEL_MARKERS):
        return False

    if any(
        marker in product_str for marker in NAMED_GLYCOSIDIC_EXCLUDED_PRODUCT_MARKERS
    ):
        return False

    if "phosphate" in product_str and not any(
        marker in product_str for marker in ALLOWED_PHOSPHO_SUGAR_PRODUCT_MARKERS
    ):
        return False

    return any(
        marker in substrate_str for marker in NAMED_GLYCOSIDIC_SUBSTRATE_MARKERS
    ) and any(marker in product_str for marker in NAMED_GLYCOSIDIC_PRODUCT_MARKERS)


class HydrolaseActingOnGlycosylBonds(Hydrolase):
    """hydrolase acting on glycosyl bonds

    Examples:
    - Alpha-amylase: starch + H2O → oligosaccharides
    - Beta-glucosidase: cellobiose + H2O → 2 glucose
    - Sucrase: sucrose + H2O → glucose + fructose
    - Lysozyme: peptidoglycan + H2O → fragments
    """

    GO_ID = "GO:0016798"  # hydrolase activity, acting on glycosyl bonds
    EC_NUMBER_PREFIX = "3.2.-.-"  # Glycosidases
    HYDROXYL_PATTERN = Chem.MolFromSmarts("[OX2H]")
    O_GLYCOSIDE_PATTERN = Chem.MolFromSmarts("[C;R1][O;X2][C;!R1]")
    EXOCYCLIC_O_GLYCOSIDE_C_PATTERN = Chem.MolFromSmarts(
        "[C;R][O;X2;!R][#6;!$([#6]=[OX1])]"
    )
    RING_ACETAL_PATTERN = Chem.MolFromSmarts("[C;R]([O;R])[O;X2]")

    # Define patterns using DSL
    PATTERNS: list[Reaction] = [
        # Simple glycoside hydrolysis: glycoside + H2O → sugar + aglycon
        var("glycoside") + p(water) >> var("sugar") + var("aglycon") + optional(h_plus),
        # Polysaccharide hydrolysis: polysaccharide + H2O → oligosaccharides
        var("polysaccharide") + p(water)
        >> var("product1") + var("product2") + optional(h_plus),
        # Multiple water molecules: substrate + n H2O → multiple products
        var("substrate") + var("waters")
        >> var("product1") + var("product2") + var("product3") + optional(h_plus),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a glycosidase using pattern matching.

        Strategy:
        1. Must be a hydrolase (parent class)
        2. Must involve carbohydrate/sugar substrates or products
        3. Must use water for hydrolysis
        4. Check for glycosidic bond cleavage patterns
        """
        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        if has_named_glycosidic_hydrolysis_label(label_lower):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on glycosyl bonds: named glycosidic "
                    "hydrolysis context"
                ),
            )

        if self._has_cyclic_glycosidic_anhydride_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on glycosyl bonds: cyclic glycosidic "
                    "anhydride ring-opening hydrolysis"
                ),
            )

        # First check if it's a hydrolase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase: {parent_result.explanation}",
            )

        # Must use water as reactant
        has_water = any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants)

        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No water reactant - not glycosidic hydrolysis",
            )

        n_glycosyl = HydrolaseHydrolyzingNGlycosylCompounds().check_membership_impl(
            reaction
        )
        if n_glycosyl.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on glycosyl bonds: matched "
                    f"hydrolase hydrolyzing N-glycosyl compounds; {n_glycosyl.explanation}"
                ),
            )

        # Look for carbohydrate/sugar indicators
        sugar_indicators = {
            # Common monosaccharides
            "CHEBI:17234",  # D-glucose
            "CHEBI:4167",  # D-glucose (alternate)
            "CHEBI:15903",  # D-fructose
            "CHEBI:16551",  # D-galactose
            "CHEBI:27667",  # beta-D-galactose
            "CHEBI:17218",  # D-mannose
            "CHEBI:26667",  # D-xylose
            "CHEBI:28645",  # L-arabinose
            "CHEBI:47013",  # D-ribose
            "CHEBI:18079",  # L-fucose
            # Amino sugars
            "CHEBI:506227",  # N-acetyl-D-glucosamine (very common in RHEA)
            "CHEBI:28009",  # N-acetyl-D-glucosamine (alternate)
            "CHEBI:17411",  # N-acetyl-D-galactosamine
            "CHEBI:5417",  # D-glucosamine
            "CHEBI:27903",  # D-galactosamine
            # Acidic sugars
            "CHEBI:35418",  # N-acetylneuraminic acid (sialic acid)
            "CHEBI:4178",  # D-glucuronic acid
            "CHEBI:15948",  # D-glucuronate
            # Disaccharides and oligosaccharides
            "CHEBI:17716",  # lactose
            "CHEBI:17992",  # sucrose
            "CHEBI:16646",  # cellobiose
            "CHEBI:28757",  # maltose
            "CHEBI:17306",  # trehalose
        }

        # Check for sugar/carbohydrate substrates or products
        has_sugar_substrate = any(
            p.chebi_id in sugar_indicators for p in reaction.left_participants
        )

        has_sugar_product = any(
            p.chebi_id in sugar_indicators for p in reaction.right_participants
        )

        # SMARTS-based glycoside detection for substrates
        has_glycoside_substrate = any(
            p.is_glycoside() for p in reaction.left_participants
        )
        has_carbohydrate_text = has_carbohydrate_text_evidence(label_lower)

        if not (
            has_sugar_substrate
            or has_sugar_product
            or (has_glycoside_substrate and has_carbohydrate_text)
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No carbohydrate/sugar substrates or products detected",
            )

        # Apply exclusions before classifying as glycosidase

        # Exclude phosphorylase reactions (use phosphate instead of water)
        has_phosphate = any(
            p.chebi_id == CHEBI_PHOSPHATE for p in reaction.left_participants
        )

        if has_phosphate:
            return ClassificationResult(
                is_member=False,
                explanation="Uses phosphate - phosphorylase not glycosidase",
            )

        # Exclude transferase reactions - detect by nucleotide products
        has_nucleotide_product = any(
            p.chebi_id in {CHEBI_UDP, CHEBI_GDP, CHEBI_ADP}
            for p in reaction.right_participants
        )

        if has_nucleotide_product:
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide product - likely glycosyltransferase not glycosidase",
            )

        # Exclude sulfatase reactions (sulfate product from sulfate ester, not glycosidic bond)
        CHEBI_SULFATE = "CHEBI:16189"
        has_sulfate_product = any(
            p.chebi_id == CHEBI_SULFATE for p in reaction.right_participants
        )
        if has_sulfate_product:
            return ClassificationResult(
                is_member=False,
                explanation="Sulfate product - sulfatase not glycosidase",
            )

        # Exclude phosphatase reactions (phosphate product from phosphate ester)
        # RHEA uses multiple ChEBI IDs for phosphate forms
        PHOSPHATE_PRODUCTS = {
            CHEBI_PHOSPHATE,  # CHEBI:43474
            "CHEBI:16838",  # polyphosphate (used in RHEA)
            "CHEBI:18367",  # phosphate (alternate)
        }
        has_phosphate_product = (
            any(p.chebi_id in PHOSPHATE_PRODUCTS for p in reaction.right_participants)
            or "phosphate" in product_str
        )
        if has_phosphate_product:
            return ClassificationResult(
                is_member=False,
                explanation="Phosphate product - phosphatase not glycosidase",
            )

        # Exclude esterase reactions (fatty acid product)
        FATTY_ACID_INDICATORS = {
            "CHEBI:35366",  # fatty acid
            "CHEBI:28868",  # fatty acid anion
        }
        has_fatty_acid_product = (
            any(
                p.chebi_id in FATTY_ACID_INDICATORS for p in reaction.right_participants
            )
            or "fatty acid" in product_str
        )
        if has_fatty_acid_product:
            return ClassificationResult(
                is_member=False,
                explanation="Fatty acid product - esterase not glycosidase",
            )

        # Exclude deacetylase reactions (acetate product from N-acetyl group, not glycosidic bond)
        CHEBI_ACETATE = "CHEBI:30089"  # acetate
        has_acetate_product = (
            any(p.chebi_id == CHEBI_ACETATE for p in reaction.right_participants)
            or "acetate" in product_str
        )
        if has_acetate_product:
            return ClassificationResult(
                is_member=False,
                explanation="Acetate product - deacetylase not glycosidase",
            )

        # Exclude lyases that release pyruvate (isochorismate lyase, etc.)
        CHEBI_PYRUVATE = "CHEBI:15361"
        has_pyruvate_product = (
            any(p.chebi_id == CHEBI_PYRUVATE for p in reaction.right_participants)
            or "pyruvate" in product_str
        )
        if has_pyruvate_product:
            return ClassificationResult(
                is_member=False, explanation="Pyruvate product - lyase not glycosidase"
            )

        # Exclude asparaginase/amidase reactions (aspartate product from amide bond)
        CHEBI_ASPARTATE = "CHEBI:29991"  # L-aspartate
        has_aspartate_product = (
            any(p.chebi_id == CHEBI_ASPARTATE for p in reaction.right_participants)
            or "aspartate" in product_str
        )
        if has_aspartate_product:
            return ClassificationResult(
                is_member=False,
                explanation="Aspartate product - asparaginase not glycosidase",
            )

        # Exclude amidase reactions (ammonia/ammonium product from amide bond)
        AMMONIUM_CHEBIS = {"CHEBI:28938", "CHEBI:16134"}  # NH4+, NH3
        has_ammonia_product = any(
            p.chebi_id in AMMONIUM_CHEBIS for p in reaction.right_participants
        )
        if has_ammonia_product:
            return ClassificationResult(
                is_member=False, explanation="Ammonia product - amidase not glycosidase"
            )

        # Exclude aminoacyl-tRNA hydrolases (act on ester bond, not glycosidic)
        has_trna_substrate = "trna" in substrate_str or "t-rna" in substrate_str
        if has_trna_substrate:
            return ClassificationResult(
                is_member=False,
                explanation="tRNA substrate - aminoacyl-tRNA hydrolase not glycosidase",
            )

        # Exclude cyclic phosphodiesterases (act on P-O-C bond, not glycosidic)
        cyclic_nucleotide_patterns = [
            "cyclic gmp",
            "cyclic amp",
            "cgmp",
            "camp",
            "3',5'-cyclic",
            "2',3'-cyclic",
        ]
        has_cyclic_nucleotide = any(
            pat in substrate_str for pat in cyclic_nucleotide_patterns
        )
        if has_cyclic_nucleotide:
            return ClassificationResult(
                is_member=False,
                explanation="Cyclic nucleotide substrate - cyclic phosphodiesterase not glycosidase",
            )

        # Exclude urea product (amidase/urease type reactions)
        UREA_CHEBIS = {"CHEBI:16199", "CHEBI:57845"}  # urea
        has_urea_product = (
            any(p.chebi_id in UREA_CHEBIS for p in reaction.right_participants)
            or "urea" in product_str
        )
        if has_urea_product:
            return ClassificationResult(
                is_member=False,
                explanation="Urea product - amidase/urease not glycosidase",
            )

        # Note: peptidoglycan synthesis exclusion removed - would need ChEBI-based detection

        # Try to match patterns
        match = match_patterns(reaction, self.PATTERNS, strict=False)

        explanation = "Glycosidase: glycosidic bond hydrolysis"

        if match.matched:
            explanation += " [pattern matched]"

        return ClassificationResult(is_member=True, explanation=explanation)

    @classmethod
    def _has_cyclic_glycosidic_anhydride_hydrolysis(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect water opening of a cyclic glycosidic anhydride."""
        if not any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants):
            return False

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
        if len(left_core) != 1 or len(right_core) != 1:
            return False

        substrate_stats = cls._cyclic_sugar_stats(left_core[0])
        product_stats = cls._cyclic_sugar_stats(right_core[0])
        if substrate_stats is None or product_stats is None:
            return False

        if any(
            substrate_stats[element] or product_stats[element]
            for element in ("nitrogen", "phosphorus", "sulfur")
        ):
            return False

        return (
            substrate_stats["carbon"] == product_stats["carbon"]
            and substrate_stats["carbon"] >= 10
            and product_stats["oxygen"] == substrate_stats["oxygen"] + 1
            and substrate_stats["rings"] == product_stats["rings"] + 1
            and substrate_stats["rings"] >= 3
            and product_stats["rings"] >= 2
            and substrate_stats["hydroxyl"] >= 4
            and product_stats["hydroxyl"] >= substrate_stats["hydroxyl"] + 1
            and substrate_stats["glycosidic_links"] >= 2
            and substrate_stats["ring_acetals"] >= 2
            and product_stats["exocyclic_o_glycoside"] >= 1
            and product_stats["ring_acetals"] >= 2
        )

    @classmethod
    def _cyclic_sugar_stats(cls, participant: Participant) -> dict[str, int] | None:
        """Return structural counts used by the cyclic anhydride rule."""
        mol = participant.get_mol()
        hydroxyl_pattern = cls.HYDROXYL_PATTERN
        o_glycoside_pattern = cls.O_GLYCOSIDE_PATTERN
        exocyclic_o_glycoside_pattern = cls.EXOCYCLIC_O_GLYCOSIDE_C_PATTERN
        ring_acetal_pattern = cls.RING_ACETAL_PATTERN
        if (
            mol is None
            or hydroxyl_pattern is None
            or o_glycoside_pattern is None
            or exocyclic_o_glycoside_pattern is None
            or ring_acetal_pattern is None
        ):
            return None

        return {
            "carbon": sum(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()),
            "nitrogen": sum(atom.GetAtomicNum() == 7 for atom in mol.GetAtoms()),
            "oxygen": sum(atom.GetAtomicNum() == 8 for atom in mol.GetAtoms()),
            "phosphorus": sum(atom.GetAtomicNum() == 15 for atom in mol.GetAtoms()),
            "sulfur": sum(atom.GetAtomicNum() == 16 for atom in mol.GetAtoms()),
            "rings": mol.GetRingInfo().NumRings(),
            "hydroxyl": len(mol.GetSubstructMatches(hydroxyl_pattern)),
            "glycosidic_links": len(mol.GetSubstructMatches(o_glycoside_pattern)),
            "exocyclic_o_glycoside": len(
                mol.GetSubstructMatches(exocyclic_o_glycoside_pattern)
            ),
            "ring_acetals": len(mol.GetSubstructMatches(ring_acetal_pattern)),
        }
