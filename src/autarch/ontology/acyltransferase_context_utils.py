"""Shared context helpers for broad acyltransferase subclasses."""

import re

from rdkit import Chem

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
)
from autarch.ontology.acetyltransferase import (
    has_n_acetyltransferase_context,
    has_o_acetyltransferase_context,
)

ACYL_PHOSPHATE_PATTERN = Chem.MolFromSmarts(
    "[CX3](=[OX1])[OX2][PX4](=[OX1])([OX2,OX1-])[OX2,OX1-]"
)
ESTER_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[OX2][#6]")
AMIDE_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")


def has_o_acyltransferase_context(reaction: Reaction) -> bool:
    """Return True for carrier-releasing acyl transfer to oxygen."""
    if has_o_acetyltransferase_context(reaction):
        return True
    if _has_non_carrier_o_acyl_transfer_context(reaction):
        return True
    if not _has_base_acyl_transfer_context(reaction):
        return False
    product_text = _side_text(reaction, 1)
    if _has_direct_n_acyl_marker(product_text) and not _has_o_acyl_text_marker(
        product_text
    ):
        return False
    return _has_product_moiety_increase(reaction, ESTER_PATTERN)


def _has_non_carrier_o_acyl_transfer_context(reaction: Reaction) -> bool:
    if (
        _has_redox_pair(reaction)
        or _has_triphosphate_coupling(reaction)
        or any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        )
    ):
        return False

    return _has_acyl_sugar_or_quinate_transfer(
        reaction
    ) or _has_lipid_sterol_o_acyl_transfer(reaction)


def _has_acyl_sugar_or_quinate_transfer(reaction: Reaction) -> bool:
    donors = [
        participant
        for participant in reaction.left_participants
        if not participant.is_thioester()
        and _count_pattern(participant, ESTER_PATTERN) > 0
    ]
    if not donors:
        return False
    if not any(
        _is_unacylated_sugar_or_quinate_product(participant)
        for participant in reaction.right_participants
    ):
        return False
    return _has_non_carrier_product_ester_gain(reaction, donors)


def _has_lipid_sterol_o_acyl_transfer(reaction: Reaction) -> bool:
    substrate_text = _side_text(reaction, 0)
    product_text = _side_text(reaction, 1)
    acceptor = any(
        marker in substrate_text
        for marker in ("sterol", "hydroxysteroid", "retinol")
    )
    donor = any(
        marker in substrate_text
        for marker in ("diacyl", "triacyl", "phosphocholine", "glycerol")
    )
    product = any(
        marker in product_text
        for marker in ("sterol ester", "hydroxysteroid ester", "retinyl ester")
    )
    leaving_group = any(
        marker in product_text
        for marker in (
            "acylglycerol",
            "acyl-sn-glycerol",
            "diacylglycerol",
            "phosphocholine",
        )
    )
    return acceptor and donor and product and leaving_group


def _has_non_carrier_product_ester_gain(
    reaction: Reaction,
    donors: list[Participant],
) -> bool:
    acceptors = [
        participant
        for participant in reaction.left_participants
        if participant not in donors
    ]
    max_acceptor_count = max(
        (_count_pattern(participant, ESTER_PATTERN) for participant in acceptors),
        default=0,
    )
    max_donor_count = max(
        (_count_pattern(participant, ESTER_PATTERN) for participant in donors),
        default=0,
    )
    return any(
        not product.is_thioester()
        and (
            _count_pattern(product, ESTER_PATTERN) > max_acceptor_count
            or _count_pattern(product, ESTER_PATTERN) > max_donor_count
        )
        for product in reaction.right_participants
    )


def _is_unacylated_sugar_or_quinate_product(participant: Participant) -> bool:
    name = _participant_name(participant)
    return _count_pattern(participant, ESTER_PATTERN) == 0 and any(
        marker in name for marker in ("glucose", "glucopyranose", "quinate")
    )


def has_n_acyltransferase_context(reaction: Reaction) -> bool:
    """Return True for carrier-releasing acyl transfer to nitrogen."""
    if has_n_acetyltransferase_context(reaction):
        return True
    if _has_additional_n_acyl_transfer_context(reaction):
        return True
    if not _has_base_acyl_transfer_context(reaction):
        return False
    substrate_text = _side_text(reaction, 0)
    product_text = _side_text(reaction, 1)
    if _has_direct_n_acyl_marker(substrate_text) and _has_o_acyl_text_marker(
        product_text
    ):
        return False
    if not _has_direct_n_acyl_marker(product_text):
        return False
    return _has_product_moiety_increase(reaction, AMIDE_PATTERN)


def _has_additional_n_acyl_transfer_context(reaction: Reaction) -> bool:
    return _has_ornithine_lipid_n_acyl_transfer(
        reaction
    ) or _has_non_carrier_n_acyl_exchange(reaction)


def _has_ornithine_lipid_n_acyl_transfer(reaction: Reaction) -> bool:
    if not _has_base_acyl_transfer_context(reaction):
        return False
    reaction_text = f"{_side_text(reaction, 0)} = {_side_text(reaction, 1)}"
    return (
        "ornithine" in reaction_text
        and "lyso-ornithine lipid" in reaction_text
        and _has_product_moiety_increase(reaction, AMIDE_PATTERN)
    )


def _has_non_carrier_n_acyl_exchange(reaction: Reaction) -> bool:
    if (
        _has_redox_pair(reaction)
        or _has_triphosphate_coupling(reaction)
        or any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        )
    ):
        return False

    substrate_text = _side_text(reaction, 0)
    product_text = _side_text(reaction, 1)
    if not (
        _has_direct_n_acyl_marker(substrate_text)
        and _has_direct_n_acyl_marker(product_text)
    ):
        return False

    return any(marker in product_text for marker in ("ornithine", "methanofuran"))


def _has_base_acyl_transfer_context(reaction: Reaction) -> bool:
    if _has_redox_pair(reaction) or _has_triphosphate_coupling(reaction):
        return False
    if not any(
        _is_acyl_donor(participant) for participant in reaction.left_participants
    ):
        return False
    if not _has_carrier_release(reaction.right_participants):
        return False
    if not _core_acceptors(reaction):
        return False
    if _is_simple_hydrolysis(reaction):
        return False
    return True


def _has_product_moiety_increase(reaction: Reaction, pattern: Chem.Mol | None) -> bool:
    acceptors = _core_acceptors(reaction)
    max_acceptor_count = max(
        (_count_pattern(participant, pattern) for participant in acceptors), default=0
    )
    return any(
        not product.is_thioester()
        and _count_pattern(product, pattern) > max_acceptor_count
        for product in reaction.right_participants
    )


def _core_acceptors(reaction: Reaction) -> list[Participant]:
    return [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS, CHEBI_COA}
        and not _is_acyl_donor(participant)
    ]


def _is_acyl_donor(participant: Participant) -> bool:
    name = _participant_name(participant)
    return (
        participant.is_thioester()
        or _matches(participant, ACYL_PHOSPHATE_PATTERN)
        or ("-coa" in name and participant.chebi_id != CHEBI_COA)
        or "acyl-[acp]" in name
        or "holo-[acp]" in name
    )


def _has_carrier_release(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_COA
        or _participant_name(participant) in {"coa", "coenzyme a", "coenzyme-a"}
        or "holo-[acp]" in _participant_name(participant)
        for participant in participants
    )


def _is_simple_hydrolysis(reaction: Reaction) -> bool:
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False
    core_left = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    return len(core_left) == 1


def _has_redox_pair(reaction: Reaction) -> bool:
    chebi_ids = _participant_ids(
        reaction.left_participants + reaction.right_participants
    )
    return (
        CHEBI_NAD_PLUS in chebi_ids
        and CHEBI_NADH in chebi_ids
        or CHEBI_NADP_PLUS in chebi_ids
        and CHEBI_NADPH in chebi_ids
    )


def _has_triphosphate_coupling(reaction: Reaction) -> bool:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)
    return (
        CHEBI_ATP in left_ids
        and bool({CHEBI_ADP, CHEBI_AMP} & right_ids)
        or CHEBI_GTP in left_ids
        and CHEBI_GDP in right_ids
    )


def _has_direct_n_acyl_marker(text: str) -> bool:
    return bool(
        re.search(
            r"\bn(?:\([^)]+\))?-(?:acyl|[a-z0-9-]*(?:oyl|yl)|\([^)]*\)[a-z0-9-]*malonamate)"
            r"|\bn\(\d+\)-\([^)]+(?:oyl|yl)\)-l-lysyl"
            r"|\b[a-z0-9-]+(?:oyl|yl)amino",
            text,
        )
    )


def _has_o_acyl_text_marker(text: str) -> bool:
    return bool(
        re.search(
            r"\bo(?:\([^)]+\))?-|\bo\([^)]+\)[,-]|oxy|ester|\bacetate\b|acetylcholine",
            text,
        )
    )


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id for participant in participants if participant.chebi_id
    }


def _side_text(reaction: Reaction, index: int) -> str:
    label = (reaction.label or "").lower()
    if "=" in label:
        return label.split("=", 1)[index]
    participants = (
        reaction.left_participants if index == 0 else reaction.right_participants
    )
    return " + ".join(_participant_name(participant) for participant in participants)


def _participant_name(participant: Participant) -> str:
    return (participant.name or "").lower()


def _matches(participant: Participant, pattern: Chem.Mol | None) -> bool:
    return _count_pattern(participant, pattern) > 0


def _count_pattern(participant: Participant, pattern: Chem.Mol | None) -> int:
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))
