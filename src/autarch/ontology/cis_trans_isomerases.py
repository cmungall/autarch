"""cis-trans isomerases."""

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.peptidyl_prolyl_cis_trans_isomerase import PeptidylProlylCisTransIsomerase
from autarch.ontology.reaction import ReactionClass

_CARBON_CARBON_DOUBLE_BOND = Chem.MolFromSmarts("[C]=[C]")
_CARBOXYLATE_OR_CARBOXYLIC_ACID = Chem.MolFromSmarts("[CX3](=O)[O;H0,H1,-]")


class CisTransIsomerases(ReactionClass):
    """cis-trans isomerases."""

    EC_NUMBER_PREFIX = "5.2.1.-"
    CHILD_CLASSES = (
        PeptidylProlylCisTransIsomerase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            super().supports_evaluation(reaction)
            or aggregate_explicit_child_supports_evaluation(
                reaction,
                cls.CHILD_CLASSES,
            )
            or has_cis_trans_isomerase_context(reaction)
            or has_free_fatty_acid_diene_isomerase_context(reaction)
        )

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Cis-trans isomerases",
        )
        if child_result.is_member:
            return child_result

        if has_cis_trans_isomerase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Cis-trans isomerase: one-substrate/one-product stereochemical "
                    "isomerization with unchanged connectivity"
                ),
            )

        if has_free_fatty_acid_diene_isomerase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Cis-trans isomerase: free fatty-acid diene "
                    "cis/trans positional isomerization"
                ),
            )

        return child_result


def has_cis_trans_isomerase_context(reaction: Reaction) -> bool:
    """Return true for simple cis/trans or E/Z stereochemical isomerization."""
    if not _has_cis_trans_text_evidence(reaction.label or ""):
        return False

    left_core = _substantive_participants(reaction.left_participants)
    right_core = _substantive_participants(reaction.right_participants)
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    return _same_connectivity_ignore_stereo(left_core[0], right_core[0])


def has_free_fatty_acid_diene_isomerase_context(reaction: Reaction) -> bool:
    """Return true for free fatty-acid diene cis/trans positional isomerization."""
    if not _has_cis_trans_text_evidence(reaction.label or ""):
        return False

    left_core = _substantive_participants(reaction.left_participants)
    right_core = _substantive_participants(reaction.right_participants)
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    left = left_core[0]
    right = right_core[0]
    if not (_is_free_fatty_acid_diene(left) and _is_free_fatty_acid_diene(right)):
        return False
    if _same_connectivity_ignore_stereo(left, right):
        return False

    return _heavy_atom_counts(left) == _heavy_atom_counts(right)


def _has_cis_trans_text_evidence(label: str) -> bool:
    label_lower = label.lower()
    if any(
        marker in label_lower
        for marker in ("proline", "[acp]", "acyl carrier", "-coa", "coa ")
    ):
        return False

    has_cis = _has_stereo_token(label_lower, "cis")
    has_trans = _has_stereo_token(label_lower, "trans")
    if has_cis and has_trans:
        return True
    if has_cis:
        return True
    if ("maleate" in label_lower and "fumarate" in label_lower) or (
        "maleyl" in label_lower and "fumaryl" in label_lower
    ):
        return True
    return _has_parenthetical_stereo(label_lower, "e") and _has_parenthetical_stereo(
        label_lower, "z"
    )


def _has_stereo_token(label: str, token: str) -> bool:
    return re.search(rf"(^|[^a-z]){re.escape(token)}([^a-z]|$)", label) is not None


def _has_parenthetical_stereo(label: str, token: str) -> bool:
    return re.search(rf"\([^)]*{re.escape(token)}[^)]*\)", label) is not None


def _substantive_participants(participants: list[Participant]) -> list[Participant]:
    return [
        participant
        for participant in participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]


def _same_connectivity_ignore_stereo(left: Participant, right: Participant) -> bool:
    left_mol = left.get_mol()
    right_mol = right.get_mol()
    if left_mol is None or right_mol is None:
        return False
    left_copy = Chem.Mol(left_mol)
    right_copy = Chem.Mol(right_mol)
    Chem.RemoveStereochemistry(left_copy)
    Chem.RemoveStereochemistry(right_copy)
    return Chem.MolToSmiles(left_copy, isomericSmiles=False) == Chem.MolToSmiles(
        right_copy, isomericSmiles=False
    )


def _is_free_fatty_acid_diene(participant: Participant) -> bool:
    mol = participant.get_mol()
    if mol is None:
        return False
    counts = _heavy_atom_counts(participant)
    if counts["C"] < 12 or counts["N"] != 0 or counts["P"] != 0 or counts["S"] != 0:
        return False
    if not _has_pattern(participant, _CARBOXYLATE_OR_CARBOXYLIC_ACID):
        return False
    return _pattern_count(participant, _CARBON_CARBON_DOUBLE_BOND) == 2


def _heavy_atom_counts(participant: Participant) -> dict[str, int]:
    mol = participant.get_mol()
    counts = {"C": 0, "N": 0, "O": 0, "P": 0, "S": 0}
    if mol is None:
        return counts
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        if symbol in counts:
            counts[symbol] += 1
    return counts


def _has_pattern(participant: Participant, pattern: Chem.Mol | None) -> bool:
    mol = participant.get_mol()
    return pattern is not None and mol is not None and mol.HasSubstructMatch(pattern)


def _pattern_count(participant: Participant, pattern: Chem.Mol | None) -> int:
    mol = participant.get_mol()
    if pattern is None or mol is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))
