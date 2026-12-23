"""Acyl-CoA mutase activity.

Operational EC 5.4.99 helper for acyl-CoA rearrangements such as
isobutyryl-CoA mutase and methylmalonyl-CoA mutase.
"""

from __future__ import annotations

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_O2,
)
from autarch.ontology.reaction import ReactionClass

SPECTATOR_IDS = {CHEBI_H_PLUS, "CHEBI:15378"}
EXCLUDED_CONTEXT_IDS = {
    CHEBI_H2O,
    CHEBI_CO2,
    CHEBI_ATP,
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_O2,
}
DOUBLE_BOND_PATTERN = Chem.MolFromSmarts("[C;X3]=[C;X3]")


class AcylCoAMutaseActivity(ReactionClass):
    """Acyl-CoA mutase activity."""

    GO_ID = None
    EC_NUMBER_PREFIX = "5.4.99.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not acyl-CoA mutase chemistry",
            )

        if any(
            participant.chebi_id in EXCLUDED_CONTEXT_IDS
            for participant in reaction.all_participants()
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Acyl-CoA mutase excludes water, CO2, redox, and nucleotide cofactors",
            )

        left_core = _substantive_participants(reaction.left_participants)
        right_core = _substantive_participants(reaction.right_participants)
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Acyl-CoA mutase requires one acyl-CoA substrate and one product",
            )

        substrate = left_core[0]
        product = right_core[0]
        if not (_is_acyl_coa_like(substrate) and _is_acyl_coa_like(product)):
            return ClassificationResult(
                is_member=False,
                explanation="Both sides must be acyl-CoA thioesters",
            )

        if _count_pattern(substrate, DOUBLE_BOND_PATTERN) or _count_pattern(
            product,
            DOUBLE_BOND_PATTERN,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Enoyl-CoA double-bond migration is not acyl-CoA mutase chemistry",
            )

        if _atom_counts(substrate) != _atom_counts(product):
            return ClassificationResult(
                is_member=False,
                explanation="Acyl-CoA mutase preserves the molecular formula",
            )

        if _connectivity_key(substrate) == _connectivity_key(product):
            return ClassificationResult(
                is_member=False,
                explanation="Only stereochemistry changed - not acyl-CoA group migration",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Acyl-CoA mutase: formula-conserved rearrangement of an acyl-CoA thioester",
        )


def _substantive_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants excluding hydron bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in SPECTATOR_IDS
        and (participant.name or "").casefold() not in {"h(+)", "hydron"}
    ]


def _is_acyl_coa_like(participant: Participant) -> bool:
    """Return True for named acyl-CoA thioesters."""
    return "coa" in (participant.name or "").casefold() and participant.is_thioester()


def _count_pattern(participant: Participant, pattern: Chem.Mol | None) -> int:
    """Count matches for one SMARTS pattern."""
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))


def _atom_counts(participant: Participant) -> Counter[int] | None:
    """Return heavy-atom counts for a participant."""
    mol = participant.get_mol()
    if mol is None:
        return None
    return Counter(atom.GetAtomicNum() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 0)


def _connectivity_key(participant: Participant) -> str | None:
    """Return a stereochemistry-free connectivity key."""
    mol = participant.get_mol()
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=False)
