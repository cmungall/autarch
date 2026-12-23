"""C-acyltransferase activity.

Catalysis of the transfer of an acyl group to a carbon acceptor.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import is_ketone
from autarch.molecules import (
    CHEBI_ACETYL_COA,
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.biochemical_context_utils import (
    is_amino_acid_like,
    nitrogen_count,
    oxygen_count,
)
from autarch.ontology.lipid_utils import carbon_count
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

EXCLUDED_AMINO_ACID_FATTY_ACYL_CONDENSATION_IDS = {
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_O2,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_SAM,
    CHEBI_SAH,
}
"""Participants indicating oxygen/redox, hydrolytic, or radical chemistry."""

EXCLUDED_SMALL_ACCEPTOR_C_ACETYLATION_IDS = {
    CHEBI_H2O,
    CHEBI_CO2,
    CHEBI_O2,
    CHEBI_H2O2,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_SAM,
    CHEBI_SAH,
}
"""Participants indicating decarboxylating, redox, hydrolytic, or radical chemistry."""

SMALL_ACCEPTOR_C_ACETYLATION_IGNORED_IDS = {
    CHEBI_ACETYL_COA,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
}
"""Carrier and spectator participants ignored when locating C-acetyl acceptors."""


class CAcyltransferaseActivity(ReactionClass):
    """C-acyltransferase activity.

    Catalysis of the transfer of an acyl group to a carbon acceptor.
    """

    GO_ID = "GO:0016408"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direct_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward

        reverse = self._check_direct_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return ClassificationResult(
            is_member=False,
            explanation="No supported c-acyltransferase activity pattern detected",
        )

    def _check_direct_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        all_ids = {
            participant.chebi_id
            for participant in left_participants + right_participants
            if participant.chebi_id
        }
        left_ids = {
            participant.chebi_id
            for participant in left_participants
            if participant.chebi_id
        }
        if CHEBI_H2O in left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Water-input condensation indicates 2.3.3-like chemistry, not direct C-acyl transfer",
            )
        if all_ids & {CHEBI_SAM, CHEBI_SAH}:
            return ClassificationResult(
                is_member=False,
                explanation="SAM-coupled assembly is outside direct C-acyltransferase context",
            )
        if _has_small_acceptor_c_acetylation_direction(
            left_participants,
            right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-acyltransferase activity: acetyl-CoA condenses with a "
                    "small carbon acceptor to form a ketone product"
                ),
            )
        if _has_amino_acid_fatty_acyl_condensation_direction(
            left_participants,
            right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "C-acyltransferase activity: amino-acid acceptor condenses "
                    "with a fatty acyl-CoA donor to form a long-chain ketone"
                ),
            )

        left_thioesters = [
            participant
            for participant in left_participants
            if participant.is_thioester()
        ]
        right_thioesters = [
            participant
            for participant in right_participants
            if participant.is_thioester()
        ]
        if len(left_thioesters) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="No supported multi-acyl C-acyltransferase donor pattern detected",
            )
        if not any(
            participant.chebi_id == CHEBI_COA for participant in right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Requires released coenzyme A",
            )
        if not right_thioesters:
            return ClassificationResult(
                is_member=False,
                explanation="Requires an acyl-thioester product",
            )

        return ClassificationResult(
            is_member=True,
            explanation="C-acyltransferase activity: condensation of acyl-thioester donors with CoA release",
        )


def has_small_acceptor_c_acetylation_context(reaction: Reaction) -> bool:
    """Return True for small carbon acceptor acetyl-CoA condensations."""
    return _has_small_acceptor_c_acetylation_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_small_acceptor_c_acetylation_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_amino_acid_fatty_acyl_condensation_direction(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    all_ids = {
        participant.chebi_id
        for participant in left_participants + right_participants
        if participant.chebi_id
    }
    right_ids = {
        participant.chebi_id
        for participant in right_participants
        if participant.chebi_id
    }
    if all_ids & EXCLUDED_AMINO_ACID_FATTY_ACYL_CONDENSATION_IDS:
        return False
    if CHEBI_CO2 not in right_ids or CHEBI_COA not in right_ids:
        return False

    donors = [
        participant
        for participant in left_participants
        if _fatty_acyl_thioester_carbon_count(participant) >= 8
    ]
    acceptors = [
        participant
        for participant in left_participants
        if is_amino_acid_like(participant) and 2 <= carbon_count(participant) <= 4
    ]
    products = [
        participant
        for participant in right_participants
        if participant.chebi_id not in {CHEBI_CO2, CHEBI_COA, CHEBI_H_PLUS}
        and not participant.is_thioester()
    ]

    for acceptor in acceptors:
        acceptor_carbons = carbon_count(acceptor)
        acceptor_nitrogens = nitrogen_count(acceptor)
        for donor in donors:
            expected_product_carbons = (
                _fatty_acyl_thioester_carbon_count(donor) + acceptor_carbons - 1
            )
            for product in products:
                if carbon_count(product) != expected_product_carbons:
                    continue
                if nitrogen_count(product) < acceptor_nitrogens:
                    continue
                if oxygen_count(product) < 1:
                    continue
                if product.smiles and is_ketone(product.smiles, product.chebi_id):
                    return True
    return False


def _fatty_acyl_thioester_carbon_count(participant: Participant) -> int:
    mol = participant.get_mol()
    if mol is None or not participant.is_thioester():
        return 0

    best_count = 0
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        has_thioester_sulfur = any(
            neighbor.GetAtomicNum() == 16
            and mol.GetBondBetweenAtoms(
                atom.GetIdx(),
                neighbor.GetIdx(),
            ).GetBondTypeAsDouble()
            == 1
            for neighbor in atom.GetNeighbors()
        )
        has_carbonyl_oxygen = any(
            neighbor.GetAtomicNum() == 8
            and mol.GetBondBetweenAtoms(
                atom.GetIdx(),
                neighbor.GetIdx(),
            ).GetBondTypeAsDouble()
            == 2
            for neighbor in atom.GetNeighbors()
        )
        if not (has_thioester_sulfur and has_carbonyl_oxygen):
            continue

        blocked = {atom.GetIdx()} | {
            neighbor.GetIdx()
            for neighbor in atom.GetNeighbors()
            if neighbor.GetAtomicNum() == 16
        }
        acyl_neighbor_carbons = [
            neighbor
            for neighbor in atom.GetNeighbors()
            if neighbor.GetAtomicNum() == 6 and neighbor.GetIdx() not in blocked
        ]
        if len(acyl_neighbor_carbons) != 1:
            continue

        chain_count = _carbon_only_fragment_size(
            start_atom=acyl_neighbor_carbons[0],
            blocked_atom_ids=blocked,
        )
        if chain_count > 0:
            best_count = max(best_count, chain_count + 1)
    return best_count


def _carbon_only_fragment_size(start_atom, blocked_atom_ids: set[int]) -> int:
    stack = [start_atom]
    seen = set(blocked_atom_ids)
    carbon_count_value = 0
    while stack:
        atom = stack.pop()
        if atom.GetIdx() in seen:
            continue
        seen.add(atom.GetIdx())
        if atom.GetAtomicNum() != 6:
            return 0
        carbon_count_value += 1
        for neighbor in atom.GetNeighbors():
            if neighbor.GetIdx() in seen:
                continue
            if neighbor.GetAtomicNum() == 6:
                stack.append(neighbor)
            elif neighbor.GetAtomicNum() != 1:
                return 0
    return carbon_count_value


def _has_small_acceptor_c_acetylation_direction(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    all_ids = {
        participant.chebi_id
        for participant in left_participants + right_participants
        if participant.chebi_id
    }
    if all_ids & EXCLUDED_SMALL_ACCEPTOR_C_ACETYLATION_IDS:
        return False
    if not any(
        participant.chebi_id == CHEBI_ACETYL_COA for participant in left_participants
    ):
        return False
    if not any(participant.chebi_id == CHEBI_COA for participant in right_participants):
        return False

    acceptors = [
        participant
        for participant in left_participants
        if _is_small_acceptor_c_acetylation_core_participant(participant)
    ]
    products = [
        participant
        for participant in right_participants
        if _is_small_acceptor_c_acetylation_core_participant(participant)
    ]
    for acceptor in acceptors:
        acceptor_carbons = carbon_count(acceptor)
        if not 1 <= acceptor_carbons <= 2:
            continue
        for product in products:
            if carbon_count(product) != acceptor_carbons + 2:
                continue
            if product.smiles and is_ketone(product.smiles, product.chebi_id):
                return True
    return False


def _is_small_acceptor_c_acetylation_core_participant(
    participant: Participant,
) -> bool:
    return (
        participant.chebi_id not in SMALL_ACCEPTOR_C_ACETYLATION_IGNORED_IDS
        and not participant.is_thioester()
    )
