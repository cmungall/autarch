"""Shared biochemical-context helpers for GO wrapper classifiers."""

from __future__ import annotations

import re

from autarch.datamodel import Participant, PolymerType
from autarch.moiety import Moiety
from autarch.ontology.lipid_utils import (
    carbon_count,
    double_bond_count,
    nitrogen_count,
    oxygen_count,
    phosphate_count,
    sulfur_count,
)

PROTEIN_POLYMERS = {PolymerType.PROTEIN, PolymerType.PEPTIDE, PolymerType.POLYPEPTIDE}
RNA_POLYMERS = {
    PolymerType.RNA,
    PolymerType.TRNA,
    PolymerType.MRNA,
    PolymerType.RRNA,
    PolymerType.POLYNUCLEOTIDE,
}
NUCLEIC_ACID_POLYMERS = RNA_POLYMERS | {PolymerType.DNA}


def _has_name_token(participant: Participant, token: str) -> bool:
    name = (participant.name or "").lower()
    return re.search(rf"(^|[^a-z]){re.escape(token)}([^a-z]|$)", name) is not None


def _name_mentions_protein_enzyme(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.polymer_type in PROTEIN_POLYMERS or any(
        token in name
        for token in (
            "kinase",
            "ligase",
            "polymerase",
            "protein",
            "receptor",
            "synthetase",
        )
    )


def is_protein_like(participant: Participant) -> bool:
    """Return True for explicit or structure-implied protein participants."""
    if participant.polymer_type in PROTEIN_POLYMERS:
        return True
    if participant.is_thioester():
        return False

    name = (participant.name or "").lower()
    if name == "generic polymer":
        return False
    if any(
        token in name
        for token in ("dna", "rna", "trna", "rrna", "mrna", "snrna", "snorna")
    ):
        return False
    return any(
        token in name
        for token in (
            "amino acid protein",
            "[protein]",
            "protein",
            "histone",
            "collagen",
            "calmodulin",
            "tubulin",
            "thioredoxin",
            "cytochrome",
        )
    )


def is_trna_like(participant: Participant) -> bool:
    """Return True when participant context identifies a tRNA substrate/product."""
    return (
        participant.polymer_type == PolymerType.TRNA
        or "trna" in (participant.name or "").lower()
    )


def is_rrna_like(participant: Participant) -> bool:
    """Return True when participant context identifies an rRNA substrate/product."""
    return (
        participant.polymer_type == PolymerType.RRNA
        or "rrna" in (participant.name or "").lower()
    )


def is_rna_like(participant: Participant) -> bool:
    """Return True for explicit RNA participants, avoiding protein enzyme names."""
    if participant.polymer_type in RNA_POLYMERS:
        return True
    if is_trna_like(participant) or is_rrna_like(participant):
        return True
    name = (participant.name or "").lower()
    if any(token in name for token in ("mrna", "snrna", "snorna")):
        return True
    if _name_mentions_protein_enzyme(participant):
        return False
    return _has_name_token(participant, "rna")


def is_nucleic_acid_like(participant: Participant) -> bool:
    """Return True for explicit RNA/DNA participant context."""
    if participant.polymer_type in NUCLEIC_ACID_POLYMERS:
        return True
    if is_rna_like(participant):
        return True
    if _name_mentions_protein_enzyme(participant):
        return False
    return _has_name_token(participant, "dna")


def is_steroid_like(participant: Participant) -> bool:
    """Return True for steroid and secosteroid-like hydrocarbon nuclei."""
    mol = participant.get_mol()
    if mol is None or participant.is_thioester():
        return False
    if phosphate_count(participant) > 0:
        return False
    if nitrogen_count(participant) > 0 or sulfur_count(participant) > 0:
        return False
    carbons = carbon_count(participant)
    if carbons < 17 or carbons > 29:
        return False
    return _has_steroid_nucleus(mol) or (
        _has_secosteroid_nucleus(mol) and double_bond_count(participant) >= 3
    )


def _ring_is_steroid_nucleus_candidate(mol, ring: tuple[int, ...]) -> bool:
    """Return True for rings compatible with a steroid nucleus."""
    atom_numbers = [
        mol.GetAtomWithIdx(atom_index).GetAtomicNum() for atom_index in ring
    ]
    if len(ring) in {5, 6} and all(atom_number == 6 for atom_number in atom_numbers):
        return True
    return (
        len(ring) == 6
        and atom_numbers.count(8) == 1
        and all(atom_number in {6, 8} for atom_number in atom_numbers)
    )


def _exactly_fused_ring_components(
    mol,
    ring_indices: list[int],
) -> list[list[int]]:
    """Group rings connected by normal two-atom fusions."""
    rings = [tuple(ring) for ring in mol.GetRingInfo().AtomRings()]
    seen: set[int] = set()
    components: list[list[int]] = []
    for start in ring_indices:
        if start in seen:
            continue
        stack = [start]
        seen.add(start)
        component = []
        while stack:
            ring_index = stack.pop()
            component.append(ring_index)
            ring_atoms = set(rings[ring_index])
            for other_index in ring_indices:
                if other_index in seen:
                    continue
                if len(ring_atoms & set(rings[other_index])) == 2:
                    seen.add(other_index)
                    stack.append(other_index)
        components.append(component)
    return components


def _has_steroid_nucleus(mol) -> bool:
    """Detect a linearly fused steroid nucleus or steroid lactone variant."""
    rings = [tuple(ring) for ring in mol.GetRingInfo().AtomRings()]
    candidate_indices = [
        index
        for index, ring in enumerate(rings)
        if _ring_is_steroid_nucleus_candidate(mol, ring)
    ]
    for component in _exactly_fused_ring_components(mol, candidate_indices):
        if len(component) != 4:
            continue
        degrees = []
        edge_count = 0
        for ring_index in component:
            degree = 0
            ring_atoms = set(rings[ring_index])
            for other_index in component:
                if other_index == ring_index:
                    continue
                exactly_fused = len(ring_atoms & set(rings[other_index])) == 2
                if exactly_fused:
                    degree += 1
                if ring_index < other_index and exactly_fused:
                    edge_count += 1
            degrees.append(degree)

        sizes = [len(rings[ring_index]) for ring_index in component]
        has_carbon_five_ring = any(
            len(rings[ring_index]) == 5
            and all(
                mol.GetAtomWithIdx(atom_index).GetAtomicNum() == 6
                for atom_index in rings[ring_index]
            )
            for ring_index in component
        )
        has_oxygen_lactone_ring = any(
            len(rings[ring_index]) == 6
            and sum(
                mol.GetAtomWithIdx(atom_index).GetAtomicNum() == 8
                for atom_index in rings[ring_index]
            )
            == 1
            for ring_index in component
        )

        if (
            sorted(degrees) == [1, 1, 2, 2]
            and edge_count == 3
            and sizes.count(6) >= 3
            and (has_carbon_five_ring or has_oxygen_lactone_ring)
        ):
            return True
    return False


def _has_secosteroid_nucleus(mol) -> bool:
    """Detect vitamin-D-like secosteroid ring remnants."""
    rings = [tuple(ring) for ring in mol.GetRingInfo().AtomRings()]
    carbon_ring_sizes = [
        len(ring)
        for ring in rings
        if len(ring) in {5, 6}
        and all(
            mol.GetAtomWithIdx(atom_index).GetAtomicNum() == 6 for atom_index in ring
        )
    ]
    return sorted(carbon_ring_sizes) == [5, 6, 6]


def is_amino_acid_like(participant: Participant) -> bool:
    """Return True for free amino-acid-like small molecules."""
    if participant.is_thioester() or is_protein_like(participant):
        return False
    if not participant.has_moiety(Moiety.AMINO_ACID):
        return False
    return (
        carbon_count(participant) >= 2
        and nitrogen_count(participant) >= 1
        and oxygen_count(participant) >= 2
    )
