"""nucleobase-containing compound kinase activity."""

from __future__ import annotations

import re

from autarch.datamodel import ClassificationResult, Reaction
from autarch.etl.label_parser import ParsedParticipant, parse_reaction_label
from autarch.ontology.deoxynucleoside_kinase import DeoxynucleosideKinase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.nucleoside_diphosphate_kinase import NucleosideDiphosphateKinase
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.uridine_cytidine_kinase import UridineCytidineKinase

NucleotideState = tuple[str, int]

NUCLEOTIDE_ABBREVIATIONS: dict[str, NucleotideState] = {
    "amp": ("a", 1),
    "adp": ("a", 2),
    "atp": ("a", 3),
    "cmp": ("c", 1),
    "cdp": ("c", 2),
    "ctp": ("c", 3),
    "gmp": ("g", 1),
    "gdp": ("g", 2),
    "gtp": ("g", 3),
    "ump": ("u", 1),
    "udp": ("u", 2),
    "utp": ("u", 3),
    "tmp": ("dt", 1),
    "tdp": ("dt", 2),
    "ttp": ("dt", 3),
    "idp": ("i", 2),
    "itp": ("i", 3),
    "damp": ("da", 1),
    "dadp": ("da", 2),
    "datp": ("da", 3),
    "dcmp": ("dc", 1),
    "dcdp": ("dc", 2),
    "dctp": ("dc", 3),
    "dgmp": ("dg", 1),
    "dgdp": ("dg", 2),
    "dgtp": ("dg", 3),
    "dump": ("du", 1),
    "dudp": ("du", 2),
    "dutp": ("du", 3),
    "dtmp": ("dt", 1),
    "dtdp": ("dt", 2),
    "dttp": ("dt", 3),
    "didp": ("di", 2),
    "ditp": ("di", 3),
}
NUCLEOSIDE_STEMS = {
    "adenosine": "a",
    "cytidine": "c",
    "guanosine": "g",
    "uridine": "u",
    "thymidine": "dt",
    "2'-deoxyadenosine": "da",
    "deoxyadenosine": "da",
    "2'-deoxycytidine": "dc",
    "deoxycytidine": "dc",
    "2'-deoxyguanosine": "dg",
    "deoxyguanosine": "dg",
    "2'-deoxyuridine": "du",
    "deoxyuridine": "du",
    "2'-deoxythymidine": "dt",
    "deoxythymidine": "dt",
}
GENERIC_NUCLEOSIDE_WORDS = (
    "nucleoside",
    "nucleotide",
    "ribonucleoside",
    "deoxyribonucleoside",
)
POLYNUCLEOTIDE_WORDS = ("dna", "rna", "polynucleotide")


def _normalized_label_name(name: str) -> str:
    """Normalize a parsed RHEA label participant name."""
    normalized = " ".join(name.casefold().replace("’", "'").split())
    return re.sub(r"^\d+\s+", "", normalized)


def _compact_name(name: str) -> str:
    """Return an alphanumeric-only key for short nucleotide names."""
    return re.sub(r"[^a-z0-9]", "", name)


def _phosphate_level(name: str) -> int:
    """Return the phosphate count signaled by a generic nucleoside label."""
    if "triphosphate" in name:
        return 3
    if "diphosphate" in name:
        return 2
    if "monophosphate" in name or "5'-phosphate" in name or "phosphate" in name:
        return 1
    return 0


def _is_polynucleotide_name(name: str) -> bool:
    """Return True for RNA/DNA labels that are not proteins or charged tRNAs."""
    return (
        any(word in name for word in POLYNUCLEOTIDE_WORDS)
        and "trna" not in name
        and "polymerase" not in name
    )


def _nucleotide_state(participant: ParsedParticipant) -> NucleotideState | None:
    """Return a nucleobase branch and phosphate level from a label participant."""
    name = _normalized_label_name(participant.name)
    compact = _compact_name(name)
    if compact in NUCLEOTIDE_ABBREVIATIONS:
        return NUCLEOTIDE_ABBREVIATIONS[compact]

    if name in NUCLEOSIDE_STEMS:
        return (NUCLEOSIDE_STEMS[name], 0)

    if _is_polynucleotide_name(name) and "dephospho" in name:
        return ("polynucleotide", 0)
    if _is_polynucleotide_name(name) and "5'-phospho" in name:
        return ("polynucleotide", 1)

    if not any(word in name for word in GENERIC_NUCLEOSIDE_WORDS):
        return None

    if "deoxyribonucleoside" in name or "2'-deoxy" in name:
        stem = "deoxyribonucleoside"
    elif "ribonucleoside" in name:
        stem = "ribonucleoside"
    else:
        stem = "nucleoside"
    return (stem, _phosphate_level(name))


def _has_participant_locations(
    left_participants: list[ParsedParticipant],
    right_participants: list[ParsedParticipant],
) -> bool:
    """Return True if a parsed label is compartmentalized transport syntax."""
    return any(
        participant.location is not None
        for participant in left_participants + right_participants
    )


def _has_opposed_single_phosphate_changes(
    left_states: list[NucleotideState],
    right_states: list[NucleotideState],
) -> bool:
    """Return True when one branch gains and another loses one phosphate."""
    has_phosphate_gain = False
    has_phosphate_loss = False
    for left_stem, left_level in left_states:
        for right_stem, right_level in right_states:
            if left_stem != right_stem:
                continue
            level_delta = right_level - left_level
            if level_delta == 1:
                has_phosphate_gain = True
            elif level_delta == -1:
                has_phosphate_loss = True
    return has_phosphate_gain and has_phosphate_loss


def _has_nucleobase_kinase_label_context(label: str) -> bool:
    """Return True for label-evident nucleobase compound kinase reactions."""
    if not label:
        return False

    left_participants, right_participants = parse_reaction_label(label)
    if _has_participant_locations(left_participants, right_participants):
        return False

    left_states = [
        state
        for participant in left_participants
        if (state := _nucleotide_state(participant)) is not None
    ]
    right_states = [
        state
        for participant in right_participants
        if (state := _nucleotide_state(participant)) is not None
    ]
    return _has_opposed_single_phosphate_changes(left_states, right_states)


class NucleobaseContainingCompoundKinase(ReactionClass):
    """nucleobase-containing compound kinase activity."""

    GO_ID = "GO:0019205"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (
        DeoxynucleosideKinase,
        UridineCytidineKinase,
        NucleosideDiphosphateKinase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(
            reaction
        ) or aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Nucleobase-containing compound kinase",
        )
        if child_result.is_member:
            return child_result

        if _has_nucleobase_kinase_label_context(reaction.label):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleobase-containing compound kinase: label shows "
                    "single-phosphate transfer between nucleobase-containing compounds"
                ),
            )

        return child_result
