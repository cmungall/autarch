"""Deacylase activity.

Catalysis of hydrolytic acyl-group removal from a substrate.
"""

from __future__ import annotations

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.deacetylase_activity import ACETATE_IDS
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.d_aminoacyl_trna_deacylase import DAminoacylTRNADeacylase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.lipid_utils import carbon_count, nitrogen_count
from autarch.ontology.reaction import IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

CHEBI_NICOTINAMIDE = "CHEBI:17154"

_ACETYL_ACYL_PATTERN = Chem.MolFromSmarts("[CH3][CX3](=[OX1])[OX2,NX3,SX2]")
_SPECTATOR_CHEBIS = {CHEBI_H_PLUS}


class DeacylaseActivity(ExplicitGoAggregate):
    """deacylase activity."""

    GO_ID = "GO:0160215"
    EC_BROAD_XREFS = ["3.5.1.-", "3.1.1.-", "2.3.1.-"]
    CONCEPT_PHRASE = "deacylase activity"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (DAminoacylTRNADeacylase,)

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(
            reaction, cls.CHILD_CLASSES
        ) or _has_deacylase_context(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            type(self).concept_phrase(),
        )
        if child_result.is_member:
            return child_result

        forward = _check_deacylase_direction(
            reaction,
            reaction.left_participants,
            reaction.right_participants,
            substrate_side_index=0,
            product_side_index=1,
        )
        if forward.is_member:
            return forward

        reverse = _check_deacylase_direction(
            reaction,
            reaction.right_participants,
            reaction.left_participants,
            substrate_side_index=1,
            product_side_index=0,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return child_result


def _has_deacylase_context(reaction: Reaction) -> bool:
    return (
        _check_deacylase_direction(
            reaction,
            reaction.left_participants,
            reaction.right_participants,
            substrate_side_index=0,
            product_side_index=1,
        ).is_member
        or _check_deacylase_direction(
            reaction,
            reaction.right_participants,
            reaction.left_participants,
            substrate_side_index=1,
            product_side_index=0,
        ).is_member
    )


def _check_deacylase_direction(
    reaction: Reaction,
    substrate_participants: list[Participant],
    product_participants: list[Participant],
    *,
    substrate_side_index: int,
    product_side_index: int,
) -> ClassificationResult:
    if not any(_is_water(participant) for participant in substrate_participants):
        return ClassificationResult(
            is_member=False,
            explanation="Requires water as a hydrolytic substrate",
        )

    if _has_acyl_coa_hydrolysis_direction(
        substrate_participants,
        product_participants,
    ):
        return ClassificationResult(
            is_member=True,
            explanation="Deacylase: hydrolytic cleavage of an acyl-CoA thioester to CoA and a carboxylate",
        )

    if _has_deacetylation_direction(
        substrate_participants,
        product_participants,
    ):
        return ClassificationResult(
            is_member=True,
            explanation="Deacylase: hydrolytic deacetylation with acetate release",
        )

    if _has_aminoacyl_trna_direction(
        substrate_participants,
        product_participants,
    ):
        return ClassificationResult(
            is_member=True,
            explanation="Deacylase: hydrolysis of an aminoacyl-tRNA to tRNA and a free amino acid",
        )

    if _has_nad_deacylation_direction(
        reaction,
        substrate_participants,
        product_participants,
        substrate_side_index=substrate_side_index,
        product_side_index=product_side_index,
    ):
        return ClassificationResult(
            is_member=True,
            explanation="Deacylase: NAD-dependent protein lysine deacylation to nicotinamide and O-acyl-ADP-ribose",
        )

    return ClassificationResult(
        is_member=False,
        explanation="No supported deacylase context matched",
    )


def _has_acyl_coa_hydrolysis_direction(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    substrate_core = [
        participant
        for participant in substrate_participants
        if not _is_water(participant) and not _is_hydron(participant)
    ]
    if not substrate_core:
        return False
    if any(not _is_acyl_coa(participant) for participant in substrate_core):
        return False
    if any(_is_acyl_coa(participant) for participant in product_participants):
        return False
    return (
        any(_is_acyl_coa(participant) for participant in substrate_participants)
        and any(_is_free_coa(participant) for participant in product_participants)
        and any(_is_acid_like(participant) for participant in product_participants)
    )


def _has_deacetylation_direction(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    if not any(_is_acetate(participant) for participant in product_participants):
        return False
    if any(
        _is_extra_cleavage_product(participant) for participant in product_participants
    ):
        return False

    substrate_core = [
        participant
        for participant in substrate_participants
        if not _is_water(participant) and not _is_hydron(participant)
    ]
    product_core = [
        participant
        for participant in product_participants
        if not _is_acetate(participant) and not _is_hydron(participant)
    ]
    if not any(_is_substantive(participant) for participant in substrate_core):
        return False
    if not any(_is_substantive(participant) for participant in product_core):
        return False

    return (
        _has_acetyl_context(substrate_core)
        or _has_deacetyl_product_context(product_core)
        or _pattern_count(substrate_core, _ACETYL_ACYL_PATTERN)
        > _pattern_count(product_core, _ACETYL_ACYL_PATTERN)
    )


def _has_aminoacyl_trna_direction(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    return (
        any(_is_charged_trna(participant) for participant in substrate_participants)
        and any(_is_free_trna(participant) for participant in product_participants)
        and any(
            _is_amino_acid_product(participant) for participant in product_participants
        )
    )


def _has_nad_deacylation_direction(
    reaction: Reaction,
    substrate_participants: list[Participant],
    product_participants: list[Participant],
    *,
    substrate_side_index: int,
    product_side_index: int,
) -> bool:
    if not any(_is_nad_plus(participant) for participant in substrate_participants):
        return False
    if not any(_is_nicotinamide(participant) for participant in product_participants):
        return False

    substrate_text = _side_text(reaction, substrate_side_index)
    product_text = _side_text(reaction, product_side_index)
    return (
        _has_protein_context(substrate_participants, substrate_text)
        and _has_protein_context(product_participants, product_text)
        and _has_acyl_marker(substrate_text)
        and "adp" in product_text
        and "ribose" in product_text
        and _has_acyl_marker(product_text)
    )


def _is_acyl_coa(participant: Participant) -> bool:
    if _is_free_coa(participant):
        return False
    name = _participant_name(participant)
    return (
        participant.is_thioester()
        or "-coa" in name
        or "acyl-coa" in name
        or "coenzyme a" in name
    )


def _is_free_coa(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_COA or name in {
        "coa",
        "coenzyme a",
        "coenzyme-a",
        "coenzyme a(4-)",
    }


def _is_acid_like(participant: Participant) -> bool:
    if participant.chebi_id in {CHEBI_COA, CHEBI_H2O, CHEBI_H_PLUS}:
        return False
    name = _participant_name(participant)
    return (
        participant.is_carboxylic_acid()
        or "acid" in name
        or "ate" in name
        or name in {"cholate", "acetate"}
    )


def _is_water(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_H2O and (not name or name in {"water", "h2o"})


def _is_hydron(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_H_PLUS or name in {"h(+)", "hydron"}


def _is_acetate(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id in ACETATE_IDS and (
        not name or "acetate" in name or "ethanoate" in name
    )


def _is_extra_cleavage_product(participant: Participant) -> bool:
    return participant.chebi_id in {
        CHEBI_CO2,
        CHEBI_NH3,
        CHEBI_NH4,
        CHEBI_PHOSPHATE,
    }


def _is_substantive(participant: Participant) -> bool:
    if (
        _is_water(participant)
        or _is_hydron(participant)
        or _is_acetate(participant)
        or _is_free_coa(participant)
        or _is_nad_plus(participant)
        or _is_nicotinamide(participant)
        or participant.chebi_id in _SPECTATOR_CHEBIS
    ):
        return False
    if participant.polymer_type is not None or participant.polymer_index is not None:
        return True
    if carbon_count(participant) >= 2:
        return True
    name = _participant_name(participant)
    return bool(name and name not in {"generic polymer"})


def _has_acetyl_context(participants: list[Participant]) -> bool:
    return any(
        _has_acetyl_marker(_participant_name(participant))
        or _has_acetyl_marker(participant.monomer or "")
        for participant in participants
    )


def _has_deacetyl_product_context(participants: list[Participant]) -> bool:
    return any(
        "deacetyl" in _participant_name(participant)
        or _participant_name(participant) == "chitosan"
        for participant in participants
    )


def _has_acetyl_marker(text: str) -> bool:
    text = text.lower()
    return (
        any(
            marker in text
            for marker in (
                "acetyl",
                "acetamido",
                "acetoxy",
            )
        )
        or re.search(r"\bacetate\b", text) is not None
    )


def _has_acyl_marker(text: str) -> bool:
    return bool(
        re.search(
            r"\b(?:acyl|acetyl|propanoyl|propionyl|butyryl|glutaryl|succinyl|lactoyl)",
            text,
        )
    )


def _is_charged_trna(participant: Participant) -> bool:
    name = _participant_name(participant)
    return (
        participant.polymer_type == "trna"
        and "trna" in name
        and not name.startswith("trna")
    ) or (
        "trna" in name and ("-" in name.split("trna", 1)[0] or "aminoacyl-trna" in name)
    )


def _is_free_trna(participant: Participant) -> bool:
    name = _participant_name(participant)
    return (
        participant.polymer_type == "trna"
        and not _is_charged_trna(participant)
        or name.startswith("trna")
        or name.startswith("a trna")
    )


def _is_amino_acid_product(participant: Participant) -> bool:
    name = _participant_name(participant)
    if _has_acyl_marker(name):
        return False
    if "amino acid" in name:
        return True
    if participant.is_carboxylic_acid() and nitrogen_count(participant) >= 1:
        return True
    return any(
        amino_acid in name
        for amino_acid in (
            "alanine",
            "cysteine",
            "glycine",
            "leucine",
            "tyrosine",
        )
    )


def _is_nad_plus(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_NAD_PLUS or name in {
        "nad(+)",
        "nad+",
        "nad(1-)",
    }


def _is_nicotinamide(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_NICOTINAMIDE
        or _participant_name(participant) == "nicotinamide"
    )


def _has_protein_context(participants: list[Participant], side_text: str) -> bool:
    return (
        "protein" in side_text
        or "lysyl" in side_text
        or any(
            participant.polymer_type == "protein"
            or "protein" in _participant_name(participant)
            or "lysyl" in _participant_name(participant)
            for participant in participants
        )
    )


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


def _pattern_count(
    participants: list[Participant],
    pattern: Chem.Mol | None,
) -> int:
    return sum(
        _participant_pattern_count(participant, pattern) for participant in participants
    )


def _participant_pattern_count(
    participant: Participant,
    pattern: Chem.Mol | None,
) -> int:
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))
