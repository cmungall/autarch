"""transferring amino groups."""

from __future__ import annotations

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_HYDRON = "CHEBI:15378"

AMINE_PATTERN = Chem.MolFromSmarts(
    "[NX3,NX4+;!$([N+](=O)[O-]);!$([N+](C)(C)C)]"
)
CARBOXYL_PATTERN = Chem.MolFromSmarts("[C;X3](=[O;X1])[O;H1,X1-]")

AMINO_GROUP_CONTEXT_MARKERS = (
    "amino",
    "glutamate",
    "leucine",
    "lysine",
    "ornithine",
    "phenylalanine",
    "tyrosine",
)
AMINO_POSITION_CONTEXT_MARKERS = (
    "3-amino",
    "4-amino",
    "5-amino",
    "amino levulinate",
    "aminolevulinate",
    "aminopentanedioate",
    "beta",
    "diamino",
    "diammonio",
    "diazanium",
)
OTHER_INTRAMOLECULAR_CONTEXT_MARKERS = (
    "anthranilate",
    "imidazole",
    "phospho",
    "ribosyl",
)


class TransferringAminoGroups(ReactionClass):
    """transferring amino groups."""

    GO_ID = "GO:0016869"
    EC_NUMBER_PREFIX = "5.4.3.-"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not intramolecular amino-group transfer",
            )

        left_core = _substantive_participants(reaction.left_participants)
        right_core = _substantive_participants(reaction.right_participants)
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Amino-group mutase requires one substrate and one product",
            )

        substrate = left_core[0]
        product = right_core[0]
        if not _same_formula_with_nitrogen(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="Substrate and product are not nitrogen-containing formula isomers",
            )

        if _connectivity_key(substrate) == _connectivity_key(product):
            return ClassificationResult(
                is_member=False,
                explanation="Only stereochemistry changed - not amino-group migration",
            )

        if not _has_amino_acid_like_context(substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="No amino-acid-like amino/carboxyl context",
            )

        if not _has_amino_position_migration_label(reaction, substrate, product):
            return ClassificationResult(
                is_member=False,
                explanation="No label evidence for amino-position migration",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Intramolecular aminotransferase: amino group migration within one molecule",
        )


def _substantive_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants excluding hydron bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in {CHEBI_H_PLUS, CHEBI_HYDRON}
        and (participant.name or "").casefold() not in {"h(+)", "hydron"}
    ]


def _atom_counts(participant: Participant) -> Counter[int] | None:
    """Return heavy-atom counts for a participant."""
    mol = participant.get_mol()
    if mol is None:
        return None
    return Counter(atom.GetAtomicNum() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 0)


def _same_formula_with_nitrogen(substrate: Participant, product: Participant) -> bool:
    """Return True for formula-conserved nitrogen-containing rearrangements."""
    substrate_counts = _atom_counts(substrate)
    product_counts = _atom_counts(product)
    return (
        substrate_counts is not None
        and product_counts is not None
        and substrate_counts == product_counts
        and substrate_counts.get(7, 0) > 0
    )


def _connectivity_key(participant: Participant) -> str | None:
    """Return a stereochemistry-free connectivity key."""
    mol = participant.get_mol()
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def _count_pattern(participant: Participant, pattern: Chem.Mol | None) -> int:
    """Count matches for one SMARTS pattern."""
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))


def _has_amino_acid_like_context(substrate: Participant, product: Participant) -> bool:
    """Return True for amino/carboxyl substrates typical of aminomutases."""
    return (
        _count_pattern(substrate, AMINE_PATTERN) > 0
        and _count_pattern(product, AMINE_PATTERN) > 0
        and _count_pattern(substrate, CARBOXYL_PATTERN) > 0
        and _count_pattern(product, CARBOXYL_PATTERN) > 0
    )


def _has_amino_position_migration_label(
    reaction: Reaction,
    substrate: Participant,
    product: Participant,
) -> bool:
    """Return True when the label describes positional amino migration."""
    text = (reaction.label or " ".join([substrate.name or "", product.name or ""])).casefold()
    if any(marker in text for marker in OTHER_INTRAMOLECULAR_CONTEXT_MARKERS):
        return False
    return any(marker in text for marker in AMINO_GROUP_CONTEXT_MARKERS) and any(
        marker in text for marker in AMINO_POSITION_CONTEXT_MARKERS
    )
