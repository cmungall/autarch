"""acetyltransferase activity."""

import re
from collections.abc import Callable

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ACETYL_COA,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.c_acyltransferase_activity import (
    has_small_acceptor_c_acetylation_context,
)
from autarch.ontology.n_terminal_amino_acid_n_alpha_acetyltransferase_nat_a import (
    NTerminalAminoAcidNAlphaAcetyltransferaseNatA,
)
from autarch.ontology.n_terminal_methionine_n_alpha_acetyltransferase_nat_b import (
    NTerminalMethionineNAlphaAcetyltransferaseNatB,
)
from autarch.ontology.n_terminal_methionine_n_alpha_acetyltransferase_nat_c import (
    NTerminalMethionineNAlphaAcetyltransferaseNatC,
)
from autarch.ontology.n_terminal_methionine_n_alpha_acetyltransferase_nat_e import (
    NTerminalMethionineNAlphaAcetyltransferaseNatE,
)
from autarch.ontology.polysialic_acid_o_acetyltransferase import (
    PolysialicAcidOAcetyltransferase,
)
from autarch.ontology.protein_specific_residual_activities import (
    CitrateLyaseACPAcetyltransferaseActivity,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_ACETYL_PHOSPHATE = "CHEBI:22191"
"""Acetyl phosphate anion used by RHEA for acetyl phosphate donors."""

CHEBI_ACETOACETYL_COA = "CHEBI:57286"
"""Acetoacetyl-CoA product used by acetyl-CoA C-acetyltransferase."""

CHEBI_HYDROSULFIDE = "CHEBI:29919"
"""Hydrosulfide substrate for sulfide acetyltransferase."""

CHEBI_THIOACETATE = "CHEBI:30320"
"""Thioacetate product for sulfide acetyltransferase."""

CHEBI_POLYPHOSPHATE = "CHEBI:16838"
"""Phosphate-like leaving group ID used by some RHEA reactions."""

ACETYL_ESTER_PATTERN = Chem.MolFromSmarts("[CH3][CX3](=[OX1])[OX2][#6]")
"""Acetyl ester product motif for O-acetyl transfer."""

ACETOXY_NITROGEN_PATTERN = Chem.MolFromSmarts("[CH3][CX3](=[OX1])[OX2][NX3]")
"""N-acetoxy product motif for hydroxylamine O-acetyl transfer."""

ACETYL_HYDROXAMATE_PATTERN = Chem.MolFromSmarts("[CH3][CX3](=[OX1])[NX3][OX2H]")
"""Acetyl hydroxamate product motif from N-hydroxy acceptors."""

N_HYDROXY_PATTERN = Chem.MolFromSmarts("[NX3][OX2H]")
"""N-hydroxy acceptor motif."""

PHOSPHOLIPID_PHOSPHATE_PATTERN = Chem.MolFromSmarts(
    "[PX4](=[OX1])([OX2,OX1-])([OX2,OX1-])[OX2]"
)
"""Phosphate ester context for generic phospholipid acetyl exchange."""

CHOLINE_PATTERN = Chem.MolFromSmarts("[N+](C)(C)C")
"""Choline head-group motif for phosphocholine acetyl donors/products."""

N_ACETYLTRANSFERASE_CHILD_CLASSES = (
    NTerminalAminoAcidNAlphaAcetyltransferaseNatA,
    NTerminalMethionineNAlphaAcetyltransferaseNatB,
    NTerminalMethionineNAlphaAcetyltransferaseNatC,
    NTerminalMethionineNAlphaAcetyltransferaseNatE,
)


class Acetyltransferase(ReactionClass):
    """acetyltransferase activity."""

    GO_ID = "GO:0016407"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (
        *N_ACETYLTRANSFERASE_CHILD_CLASSES,
        PolysialicAcidOAcetyltransferase,
        CitrateLyaseACPAcetyltransferaseActivity,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(
            reaction
        ) or aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Acetyltransferase",
        )
        if child_result.is_member:
            return child_result

        supported_context = _supported_residual_acetyltransferase_context(reaction)
        if supported_context is not None:
            return ClassificationResult(
                is_member=True,
                explanation=f"Acetyltransferase: {supported_context}",
            )

        if has_acetyltransferase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acetyltransferase: acetyl donor converted to leaving group "
                    "with acetylated product"
                ),
            )

        return child_result


def has_acetyltransferase_context(reaction: Reaction) -> bool:
    """Return True for simple acetyl donor to acetylated product transfer."""
    return (
        _has_non_carrier_n_acetyl_exchange(reaction)
        or _has_intramolecular_n_hydroxy_o_acetyl_rearrangement(reaction)
    ) or (
        _has_acetyl_donor_to_leaving_group(reaction)
        and _has_substantive_acceptor(reaction)
        and (_has_acetylated_product(reaction) or _has_deacetyl_substrate(reaction))
    )


def _supported_residual_acetyltransferase_context(reaction: Reaction) -> str | None:
    """Return narrow acetyl-specific contexts outside N/O-acetyl products."""
    if _has_acetyl_coa_self_condensation(reaction):
        return "two acetyl-CoA donors condense to acetoacetyl-CoA with CoA release"
    if has_small_acceptor_c_acetylation_context(reaction):
        return (
            "acetyl-CoA condenses with a small carbon acceptor to form a ketone product"
        )
    if _has_lipid_acetyl_exchange(reaction):
        return "acetyl group transfers between phospholipid and phosphocholine lipids"
    if _has_sulfide_s_acetylation(reaction):
        return "acetyl-CoA transfers acetyl to hydrosulfide, forming thioacetate"
    return None


def _has_acetyl_coa_self_condensation(reaction: Reaction) -> bool:
    return (
        _count_chebi(reaction.left_participants, CHEBI_ACETYL_COA) >= 2
        and _has_participant_with_chebi(
            reaction.right_participants,
            CHEBI_ACETOACETYL_COA,
        )
        and _has_participant_with_chebi(reaction.right_participants, CHEBI_COA)
    )


def _has_sulfide_s_acetylation(reaction: Reaction) -> bool:
    return (
        _has_participant_with_chebi(reaction.left_participants, CHEBI_HYDROSULFIDE)
        and _has_participant_with_chebi(reaction.left_participants, CHEBI_ACETYL_COA)
        and _has_participant_with_chebi(reaction.right_participants, CHEBI_THIOACETATE)
        and _has_participant_with_chebi(reaction.right_participants, CHEBI_COA)
    )


def _has_lipid_acetyl_exchange(reaction: Reaction) -> bool:
    excluded_ids = {CHEBI_ACETYL_COA, CHEBI_COA, CHEBI_H2O}
    all_ids = {
        participant.chebi_id
        for participant in reaction.left_participants + reaction.right_participants
        if participant.chebi_id
    }
    if all_ids & excluded_ids:
        return False

    left_core = _structural_participants(reaction.left_participants)
    right_core = _structural_participants(reaction.right_participants)
    if len(left_core) != 2 or len(right_core) != 2:
        return False

    left_acetylated = _acetyl_ester_participants(left_core)
    right_acetylated = _acetyl_ester_participants(right_core)
    if len(left_acetylated) != 1 or len(right_acetylated) != 1:
        return False
    if _total_acetyl_ester_count(left_core) != 1:
        return False
    if _total_acetyl_ester_count(right_core) != 1:
        return False
    if not all(
        _count_pattern(participant, PHOSPHOLIPID_PHOSPHATE_PATTERN) > 0
        for participant in left_core + right_core
    ):
        return False

    acetyl_donor = left_acetylated[0]
    acetyl_product = right_acetylated[0]
    return (
        _count_pattern(acetyl_donor, CHOLINE_PATTERN) > 0
        and _count_pattern(acetyl_product, CHOLINE_PATTERN) == 0
        and any(
            participant is not acetyl_product
            and _count_pattern(participant, CHOLINE_PATTERN) > 0
            for participant in right_core
        )
    )


def _structural_participants(participants: list[Participant]) -> list[Participant]:
    return [
        participant
        for participant in participants
        if participant.smiles and participant.chebi_id != CHEBI_H_PLUS
    ]


def _acetyl_ester_participants(
    participants: list[Participant],
) -> list[Participant]:
    return [
        participant
        for participant in participants
        if _count_pattern(participant, ACETYL_ESTER_PATTERN) > 0
    ]


def _total_acetyl_ester_count(participants: list[Participant]) -> int:
    return sum(
        _count_pattern(participant, ACETYL_ESTER_PATTERN)
        for participant in participants
    )


def has_n_acetyltransferase_context(reaction: Reaction) -> bool:
    """Return True for acetyl transfer yielding an N-acetyl product."""
    if _has_non_carrier_n_acetyl_exchange(reaction):
        return True
    if not (
        _has_acetyl_donor_to_leaving_group(reaction)
        and _has_substantive_acceptor(reaction)
    ):
        return False

    product_text = _side_text(reaction, 1)
    if not _has_n_acetyl_marker(product_text):
        return False

    substrate_text = _side_text(reaction, 0)
    return not (
        _has_n_acetyl_marker(substrate_text) and _has_o_acetyl_marker(product_text)
    )


def has_o_acetyltransferase_context(reaction: Reaction) -> bool:
    """Return True for acetyl transfer yielding an O-acetyl or ester product."""
    if _has_acetoxy_nitrogen_product(reaction):
        return True

    return (
        _has_acetyl_donor_to_leaving_group(reaction)
        and _has_substantive_acceptor(reaction)
        and (
            _has_o_acetyl_marker(_side_text(reaction, 1))
            or _has_o_deacetyl_substrate(reaction)
            or _has_product_acetyl_ester_increase(reaction)
            or _has_n_hydroxy_acetylation(reaction)
        )
    )


def _has_acetyl_donor_to_leaving_group(reaction: Reaction) -> bool:
    acetyl_coa_to_coa = _has_participant(
        reaction.left_participants,
        _is_acetyl_coa,
    ) and _has_participant(reaction.right_participants, _is_coa)
    acetyl_phosphate_to_phosphate = _has_participant(
        reaction.left_participants,
        _is_acetyl_phosphate,
    ) and _has_participant(reaction.right_participants, _is_phosphate)
    return acetyl_coa_to_coa or acetyl_phosphate_to_phosphate


def _has_participant_with_chebi(participants: list[Participant], chebi_id: str) -> bool:
    return any(participant.chebi_id == chebi_id for participant in participants)


def _count_chebi(participants: list[Participant], chebi_id: str) -> int:
    return sum(
        max(participant.count, 1)
        for participant in participants
        if participant.chebi_id == chebi_id
    )


def _has_substantive_acceptor(reaction: Reaction) -> bool:
    return any(
        not _is_ignored_acceptor(participant)
        for participant in reaction.left_participants
    )


def _has_acetylated_product(reaction: Reaction) -> bool:
    product_text = _side_text(reaction, 1)
    return bool(
        re.search(
            r"\b(?:n(?:\([^)]+\))?-|o-|s-)?acetyl|"
            r"acetamido|acetoxy|\bacetate\b|acetylcholine",
            product_text,
        )
    )


def _has_deacetyl_substrate(reaction: Reaction) -> bool:
    return "deacetyl" in _side_text(reaction, 0)


def _has_o_deacetyl_substrate(reaction: Reaction) -> bool:
    return "o-deacetyl" in _side_text(reaction, 0)


def _has_non_carrier_n_acetyl_exchange(reaction: Reaction) -> bool:
    if any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    substrate_text = _side_text(reaction, 0)
    product_text = _side_text(reaction, 1)
    return (
        _has_n_acetyl_marker(substrate_text)
        and _has_n_acetyl_marker(product_text)
        and "ornithine" in product_text
    )


def _has_intramolecular_n_hydroxy_o_acetyl_rearrangement(
    reaction: Reaction,
) -> bool:
    if _has_acetyl_donor_to_leaving_group(reaction):
        return False
    if len(reaction.left_participants) != 1 or len(reaction.right_participants) != 1:
        return False
    return any(
        _count_pattern(participant, N_HYDROXY_PATTERN) > 0
        for participant in reaction.left_participants
    ) and _has_acetoxy_nitrogen_product(reaction)


def _has_product_acetyl_ester_increase(reaction: Reaction) -> bool:
    return _has_product_pattern_increase(reaction, ACETYL_ESTER_PATTERN)


def _has_acetoxy_nitrogen_product(reaction: Reaction) -> bool:
    return _has_product_pattern_increase(reaction, ACETOXY_NITROGEN_PATTERN)


def _has_n_hydroxy_acetylation(reaction: Reaction) -> bool:
    return any(
        _count_pattern(participant, N_HYDROXY_PATTERN) > 0
        for participant in reaction.left_participants
    ) and _has_product_pattern_increase(reaction, ACETYL_HYDROXAMATE_PATTERN)


def _has_product_pattern_increase(
    reaction: Reaction,
    pattern: Chem.Mol | None,
) -> bool:
    max_left = max(
        (
            _count_pattern(participant, pattern)
            for participant in reaction.left_participants
            if not participant.is_thioester()
        ),
        default=0,
    )
    return any(
        not participant.is_thioester()
        and _count_pattern(participant, pattern) > max_left
        for participant in reaction.right_participants
    )


def _has_n_acetyl_marker(text: str) -> bool:
    return bool(
        re.search(
            r"\bn(?:\([^)]+\))?-acetyl|\bn-acetyl|acetamido",
            text,
        )
    )


def _has_o_acetyl_marker(text: str) -> bool:
    return bool(
        re.search(
            r"\bo-acetyl|acetoxy|\bacetate\b|acetylcholine|\bacetyl ester\b",
            text,
        )
    )


def _side_text(reaction: Reaction, index: int) -> str:
    label = (reaction.label or "").lower()
    if "=" in label:
        return label.split("=", 1)[index]

    participants = (
        reaction.left_participants if index == 0 else reaction.right_participants
    )
    return " + ".join((participant.name or "").lower() for participant in participants)


def _has_participant(
    participants: list[Participant],
    predicate: Callable[[Participant], bool],
) -> bool:
    return any(predicate(participant) for participant in participants)


def _is_acetyl_coa(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_ACETYL_COA or _normalized_name(
        participant
    ) in {
        "acetyl-coa",
        "acetyl-coenzyme-a",
    }


def _is_coa(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_COA or _normalized_name(participant) in {
        "coa",
        "coenzyme-a",
    }


def _is_acetyl_phosphate(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_ACETYL_PHOSPHATE or _normalized_name(
        participant
    ).startswith("acetyl-phosphate")


def _is_phosphate(participant: Participant) -> bool:
    return participant.chebi_id in {
        CHEBI_PHOSPHATE,
        CHEBI_POLYPHOSPHATE,
    } or _normalized_name(participant) in {
        "phosphate",
        "polyphosphate",
    }


def _is_ignored_acceptor(participant: Participant) -> bool:
    return (
        participant.chebi_id
        in {
            CHEBI_ACETYL_COA,
            CHEBI_ACETYL_PHOSPHATE,
            CHEBI_H2O,
            CHEBI_H_PLUS,
        }
        or _is_acetyl_coa(participant)
        or _is_acetyl_phosphate(participant)
    )


def _normalized_name(participant: Participant) -> str:
    return (participant.name or "").lower().replace(" ", "-").strip()


def _count_pattern(participant: Participant, pattern: Chem.Mol | None) -> int:
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))
