"""Aminotransferase reaction classification using pattern DSL.

Aminotransferases (transaminases) are transferases that move amino groups.

NOTE: Previous complex implementation had 0% precision (30 FPs, 0 TPs, 11 FNs).
Simplified to focus on core aminotransferase pattern: amino acid + keto acid exchange.
Pattern was too broad and missed actual aminotransferases. Staying SIMPLE and DECLARATIVE.
"""

from collections.abc import Iterable

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE
from autarch.ontology.transferase import Transferase
from autarch.pattern_dsl import var
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H_PLUS,
    alanine,
    alpha_ketoglutarate,
    aspartate,
    glutamate,
    oxaloacetate,
    p,
    pyruvate,
)


CHEBI_2_OXOGLUTARATE = "CHEBI:16810"
CHEBI_D_GLUTAMATE = "CHEBI:29986"
CHEBI_L_ALANINE = "CHEBI:57972"
CHEBI_L_GLUTAMATE = "CHEBI:29985"
CHEBI_PYRUVATE = "CHEBI:15361"
CHEBI_SAM_ZWITTERION = "CHEBI:59789"

AMINO_KETO_CHEBI_PAIRS = (
    ((CHEBI_L_ALANINE,), (CHEBI_PYRUVATE,)),
    ((CHEBI_L_GLUTAMATE, CHEBI_D_GLUTAMATE), (CHEBI_2_OXOGLUTARATE,)),
    (("CHEBI:57511",), ("CHEBI:57536",)),  # cephalosporin C/keto precursor
    (("CHEBI:58035",), ("CHEBI:58291",)),  # guanidino-scyllo-inositol pair
    ((CHEBI_SAM_ZWITTERION,), ("CHEBI:16490",)),  # SAM/methionine oxo analog
    (("CHEBI:149469",), ("CHEBI:149468",)),  # diamino/oxo biotin precursor
)

AMINO_KETO_PAIR_MARKERS = (
    (("alanine",), ("pyruvate",)),
    (
        ("glutamate", "glutamic acid"),
        ("2-oxoglutarate", "2-oxoglutaric", "alpha-ketoglutarate"),
    ),
    (("aspartate", "aspartic acid"), ("oxaloacetate",)),
    (("glycine",), ("glyoxylate",)),
    (("serine",), ("3-hydroxypyruvate",)),
    (
        ("methionine",),
        (
            "4-methylsulfanyl-2-oxobutanoate",
            "4-methylthio-2-oxobutanoate",
            "methylthio)-2-oxocarboxylate",
        ),
    ),
    (("lysine",), ("2-amino-6-oxohexanoate", "allysine")),
    (("asparagine",), ("2-oxosuccinamate",)),
    (("ornithine",), ("glutamate 5-semialdehyde",)),
    (("phenylalanine",), ("phenylpyruvate", "phenylpyruvic")),
    (("tyrosine",), ("4-hydroxyphenylpyruvate", "hydroxyphenylpyruvate")),
    (("tryptophan",), ("indole-3-pyruvate", "indolepyruvate")),
    (("valine",), ("3-methyl-2-oxobutanoate", "2-oxoisovalerate")),
    (("isoleucine",), ("3-methyl-2-oxopentanoate", "3-methyl-2-oxovalerate")),
    (("leucine",), ("4-methyl-2-oxopentanoate", "2-oxoisocaproate")),
    (("l-alpha-amino acid",), ("2-oxocarboxylate",)),
    (("glutamine",), ("2-oxoglutaramate",)),
    (("taurine",), ("sulfoacetaldehyde",)),
    (("pyridoxamine",), ("pyridoxal",)),
    (
        ("beta-alanine", "3-aminopropanoate"),
        ("3-oxopropanoate", "malonate semialdehyde"),
    ),
    (
        ("4-aminobutanoate", "gamma-aminobutyric acid"),
        ("succinate semialdehyde", "4-oxobutanoate"),
    ),
    (
        ("(2-aminoethyl)phosphonate", "2-aminoethylphosphonate"),
        ("phosphonoacetaldehyde",),
    ),
    (
        ("3-amino-2-methylpropanoate", "3-aminoisobutyrate"),
        ("2-methyl-3-oxopropanoate",),
    ),
    (("aminomalonate",), ("oxomalonate",)),
    (("kynurenine",), ("4-(2-aminophenyl)-2,4-dioxobutanoate",)),
    (("arogenate",), ("prephenate",)),
    (
        ("2,4-diaminobutanoate", "diazaniumylbutyrate"),
        ("aspartate 4-semialdehyde", "aspartic acid 4-semialdehyde"),
    ),
    (("5-aminolevulinate", "5-ammoniolevulinate"), ("4,5-dioxopentanoate",)),
    (("1-amino-1-deoxy-scyllo-inositol",), ("scyllo-inosose",)),
    (
        ("aromatic l-alpha-amino acid", "aromatic amino acid"),
        ("aromatic oxo-acid", "aromatic 2-oxo acid"),
    ),
)


WATER_COUPLED_IMINE_PAIR_MARKERS = (
    (("putrescine",), ("1-pyrroline", "1-pyrrolinium")),
    (("diaminopimelate",), ("tetrahydrodipicolinate",)),
)

NUCLEOTIDE_ACTIVATION_LABEL_MARKERS = (
    "atp",
    "adp",
    "amp",
    "gtp",
    "gdp",
    "gmp",
    "ctp",
    "utp",
    "diphosphate",
)


class Transaminase(Transferase):
    """transaminase

    Examples:
    - ALT (alanine aminotransferase): alanine + α-ketoglutarate → pyruvate + glutamate
    - AST (aspartate aminotransferase): aspartate + α-ketoglutarate → oxaloacetate + glutamate
    - Requires PLP (pyridoxal phosphate) as cofactor (usually regenerated)
    """

    GO_ID = "GO:0008483"  # transaminase activity
    EC_NUMBER_PREFIX = "2.6.1.-"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    # Define patterns using DSL
    PATTERNS: list[Reaction] = [
        # Classic aminotransferase: amino_acid1 + keto_acid1 → keto_acid2 + amino_acid2
        var("amino_acid1") + var("keto_acid1")
        >> var("keto_acid2") + var("amino_acid2"),
        # ALT: alanine + α-ketoglutarate → pyruvate + glutamate
        p(alanine) + p(alpha_ketoglutarate) >> p(pyruvate) + p(glutamate),
        # AST: aspartate + α-ketoglutarate → oxaloacetate + glutamate
        p(aspartate) + p(alpha_ketoglutarate) >> p(oxaloacetate) + p(glutamate),
        # With cofactor (PLP usually regenerated so not shown): aa1 + ka1 + cofactor → ka2 + aa2 + cofactor
        var("amino_acid1") + var("keto_acid1") + var("cofactor")
        >> var("keto_acid2") + var("amino_acid2") + var("cofactor"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an aminotransferase using SIMPLE pattern matching.

        SIMPLE APPROACH: Look for a paired amino/keto exchange in the RHEA label,
        then fall back to the classic 2-oxoglutarate to glutamate signature.
        Both routes stay within simple exchange chemistry and reject hydrolysis.
        """
        common_pair_exchange = _has_common_amino_keto_exchange(reaction)
        if common_pair_exchange:
            return ClassificationResult(
                is_member=True,
                explanation="Aminotransferase: common amino/keto acid half-reactions exchange an amino group",
            )

        if _has_identifier_backed_amino_keto_exchange(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Aminotransferase: identifier-backed amino/keto half-reaction pairs exchange an amino group",
            )

        if _has_water_coupled_imine_transamination(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Aminotransferase: 2-oxoglutarate accepts an amino group during water-coupled imine formation",
            )

        if _has_glutamine_amide_n_transfer_to_amino_product(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Aminotransferase: glutamine amide nitrogen forms an amino product with glutamate coproduct",
            )

        # Must have 2-oxoglutarate (α-ketoglutarate) - the universal amino acceptor/donor
        has_oxoglutarate = any(
            p.chebi_id == CHEBI_2_OXOGLUTARATE for p in reaction.left_participants
        )

        if not has_oxoglutarate:
            return ClassificationResult(
                is_member=False,
                explanation="No 2-oxoglutarate - not classic aminotransferase",
            )

        # Must have glutamate as product (from 2-oxoglutarate + amino group)
        has_glutamate_product = any(
            p.chebi_id == CHEBI_L_GLUTAMATE for p in reaction.right_participants
        )

        if not has_glutamate_product:
            return ClassificationResult(
                is_member=False,
                explanation="No glutamate product - not classic aminotransferase",
            )

        # Must be 2→2 reaction (amino acid exchange, not synthesis/degradation)
        if (
            len(reaction.left_participants) != 2
            or len(reaction.right_participants) != 2
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Not 2→2 reaction - aminotransferases exchange amino groups",
            )

        # Must not involve water (not hydrolytic)
        has_water = any(
            p.chebi_id == CHEBI_H2O
            for p in reaction.left_participants + reaction.right_participants
        )

        if has_water:
            return ClassificationResult(
                is_member=False,
                explanation="Water involved - amino transfer is not hydrolytic",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Aminotransferase: 2-oxoglutarate + amino acid → glutamate + keto acid",
        )


def _has_common_amino_keto_exchange(reaction: Reaction) -> bool:
    """Return True for common aminotransferase half-reaction pair exchanges."""
    if not reaction.label or "=" not in reaction.label:
        return False

    left_text, right_text = (part.lower() for part in reaction.label.split("=", 1))
    if (
        _side_label_core_count(left_text) != 2
        or _side_label_core_count(right_text) != 2
    ):
        return False

    if "h2o" in left_text or "h2o" in right_text:
        return False

    if any(
        participant.chebi_id == CHEBI_H2O
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    amino_to_keto = False
    keto_to_amino = False
    for amino_markers, keto_markers in AMINO_KETO_PAIR_MARKERS:
        if _contains_marker(left_text, amino_markers) and _contains_marker(
            right_text, keto_markers
        ):
            amino_to_keto = True
        if _contains_marker(left_text, keto_markers) and _contains_marker(
            right_text, amino_markers
        ):
            keto_to_amino = True

    return amino_to_keto and keto_to_amino


def _has_identifier_backed_amino_keto_exchange(reaction: Reaction) -> bool:
    """Return True for identifier-backed aminotransferase half-reaction pairs."""
    if any(
        participant.chebi_id == CHEBI_H2O
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_ids = _core_chebi_ids(reaction.left_participants)
    right_ids = _core_chebi_ids(reaction.right_participants)
    if len(left_ids) != 2 or len(right_ids) != 2:
        return False

    amino_to_keto_pairs: set[int] = set()
    keto_to_amino_pairs: set[int] = set()
    for index, (amino_ids, keto_ids) in enumerate(AMINO_KETO_CHEBI_PAIRS):
        if set(left_ids) & set(amino_ids) and set(right_ids) & set(keto_ids):
            amino_to_keto_pairs.add(index)
        if set(left_ids) & set(keto_ids) and set(right_ids) & set(amino_ids):
            keto_to_amino_pairs.add(index)

    return any(
        amino_to_keto_index != keto_to_amino_index
        for amino_to_keto_index in amino_to_keto_pairs
        for keto_to_amino_index in keto_to_amino_pairs
    )


def _has_water_coupled_imine_transamination(reaction: Reaction) -> bool:
    """Return True for imine-forming aminotransferases that release water."""
    left_text, right_text = _label_sides(reaction.label)
    if not left_text:
        return False

    if (
        "2-oxoglutarate" not in left_text
        or "glutamate" not in right_text
        or "h2o" not in right_text
    ):
        return False

    if (
        _side_label_core_count_without_water(left_text) != 2
        or _side_label_core_count_without_water(right_text) != 2
    ):
        return False

    return any(
        _contains_marker(left_text, amino_markers)
        and _contains_marker(right_text, imine_markers)
        for amino_markers, imine_markers in WATER_COUPLED_IMINE_PAIR_MARKERS
    )


def _has_glutamine_amide_n_transfer_to_amino_product(reaction: Reaction) -> bool:
    """Return True for glutamine amide-N transfer into amino products."""
    left_text, right_text = _label_sides(reaction.label)
    if not left_text:
        return False

    if "glutamine" not in left_text or "glutamate" not in right_text:
        return False

    if "h2o" in left_text or "h2o" in right_text:
        return False

    if (
        _side_label_core_count_without_water(left_text) != 2
        or _side_label_core_count_without_water(right_text) != 2
    ):
        return False

    if _contains_marker(left_text + right_text, NUCLEOTIDE_ACTIVATION_LABEL_MARKERS):
        return False

    return _contains_marker(right_text, ("amino", "glucosamine"))


def _label_sides(label: str | None) -> tuple[str, str]:
    if not label or "=" not in label:
        return "", ""
    left_text, right_text = label.split("=", 1)
    return left_text.lower(), right_text.lower()


def _contains_marker(text: str, markers: tuple[str, ...]) -> bool:
    return any(marker in text for marker in markers)


def _core_chebi_ids(participants: Iterable[Participant]) -> tuple[str, ...]:
    chebi_ids: list[str] = []
    for participant in participants:
        chebi_id = participant.chebi_id
        if chebi_id is None or chebi_id == CHEBI_H_PLUS:
            continue
        chebi_ids.append(chebi_id)
    return tuple(chebi_ids)


def _side_label_core_count(side_text: str) -> int:
    parts = [part.strip() for part in side_text.split(" + ")]
    return sum(1 for part in parts if part and part != "h(+)")


def _side_label_core_count_without_water(side_text: str) -> int:
    parts = [part.strip() for part in side_text.split(" + ")]
    return sum(1 for part in parts if part and part not in {"h(+)", "h2o"})
