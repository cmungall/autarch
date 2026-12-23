"""Utilities for transport-classifier substrate family detection.

These helpers keep transport subclasses focused on the transported substrate
family rather than repeating transport-pair bookkeeping in each classifier.
"""

from __future__ import annotations

import re

from rdkit import Chem

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.etl.label_parser import parse_reaction_label
from autarch.moiety import Moiety
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
)

CHEBI_POLYPHOSPHATE = "CHEBI:16838"
CHEBI_SODIUM = "CHEBI:29101"
CHEBI_POTASSIUM = "CHEBI:29103"
CHEBI_CHLORIDE = "CHEBI:17996"
KNOWN_INORGANIC_CATION_IDS = {
    CHEBI_H_PLUS,
    CHEBI_SODIUM,
    CHEBI_POTASSIUM,
    "CHEBI:29105",  # lithium(1+)
    "CHEBI:29106",  # cesium(1+)
    "CHEBI:29107",  # rubidium(1+)
    "CHEBI:29108",  # calcium(2+)
    "CHEBI:29033",  # Fe(2+)
    "CHEBI:29034",  # Fe(3+)
    "CHEBI:29104",  # magnesium(2+)
}
KNOWN_MONOATOMIC_ANION_IDS = {
    CHEBI_CHLORIDE,
    "CHEBI:17051",  # fluoride
    "CHEBI:15858",  # bromide
    "CHEBI:16382",  # iodide
}
KNOWN_TRANSITION_METAL_IDS = {
    "CHEBI:29033",  # Fe(2+)
    "CHEBI:29034",  # Fe(3+)
    "CHEBI:29035",  # Mn(2+)
    "CHEBI:29036",  # Cu(2+)
    "CHEBI:29105",  # Zn(2+)
    "CHEBI:48775",  # Cd(2+)
    "CHEBI:48828",  # Co(2+)
    "CHEBI:49468",  # Ag(+)
    "CHEBI:49552",  # Cu(+)
    "CHEBI:49786",  # Ni(2+)
}
TRANSITION_METAL_ATOMIC_NUMBERS = {
    *range(21, 31),
    *range(39, 49),
    *range(72, 81),
}
CHEBI_GENERIC_AMINO_ACID_PROTEIN = "CHEBI:83228"
CHEBI_GENERIC_DIPEPTIDE = "CHEBI:90799"
CHEBI_GENERIC_GLUTATHIONE_CHAIN = "CHEBI:131728"
CHEBI_GENERIC_QUATERNARY_AMMONIUM_CARRIER = "CHEBI:35267"
CHEBI_GENERIC_ACYL_COA_CARRIER = "CHEBI:58342"
CHEBI_GENERIC_COBALAMIN_CARRIER = "CHEBI:140785"
CHEBI_GENERIC_GLUTATHIONE_CARRIER = "CHEBI:90779"

TRANSPORT_SPECTATOR_IDS = {
    CHEBI_ATP,
    CHEBI_ADP,
    CHEBI_GTP,
    CHEBI_GDP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
    CHEBI_POLYPHOSPHATE,
}

Direction = tuple[str, str]

GENERIC_AMINO_PEPTIDE_IDS = {
    CHEBI_GENERIC_AMINO_ACID_PROTEIN,
    CHEBI_GENERIC_DIPEPTIDE,
    CHEBI_GENERIC_GLUTATHIONE_CHAIN,
}

SUPPORTED_POLAR_AMINO_ACID_IDS = {
    "CHEBI:62031",
    "CHEBI:32682",
    "CHEBI:46911",
    "CHEBI:32551",
}

GENERIC_TRANSPORT_CARRIER_PLACEHOLDER_IDS = {
    CHEBI_GENERIC_QUATERNARY_AMMONIUM_CARRIER,
    CHEBI_GENERIC_ACYL_COA_CARRIER,
    CHEBI_GENERIC_COBALAMIN_CARRIER,
    CHEBI_GENERIC_GLUTATHIONE_CARRIER,
}

CARBOHYDRATE_POLYMER_TYPES = {
    PolymerType.GLUCAN,
    PolymerType.STARCH,
    PolymerType.GLYCOGEN,
    PolymerType.CELLULOSE,
    PolymerType.CHITIN,
    PolymerType.CHITOSAN,
    PolymerType.PEPTIDOGLYCAN,
    PolymerType.SIALIC_ACID_POLYMER,
    PolymerType.GALACTURONAN,
    PolymerType.FRUCTAN,
    PolymerType.POLYSACCHARIDE,
    PolymerType.TEICHOIC_ACID,
}

AMINO_PEPTIDE_POLYMER_TYPES = {
    PolymerType.PROTEIN,
    PolymerType.PEPTIDE,
    PolymerType.POLYPEPTIDE,
}

AMIDE_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")
CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
RING_OXYGEN_PATTERN = Chem.MolFromSmarts("[O;R]")
ALPHA_AMINO_ACID_PATTERN = Chem.MolFromSmarts(
    "[NX3,NX4+;!$([N+](C)(C)C)][CX4][CX3](=[OX1])[O-,$([OX2H1])]"
)
CARBOXYL_PATTERN = Chem.MolFromSmarts("[C;X3](=[O;X1])[O;H1,X1-]")


def transported_pairs(reaction: Reaction) -> list[tuple[Participant, Participant]]:
    """Return transported participant pairs across the membrane."""
    pairs: list[tuple[Participant, Participant]] = []
    for left_participant in reaction.left_participants:
        for right_participant in reaction.right_participants:
            if (
                left_participant.is_same_molecule(right_participant)
                and left_participant.location != right_participant.location
            ):
                pairs.append((left_participant, right_participant))
    return pairs


def transport_identity(participant: Participant) -> tuple[str, str]:
    """Return a stable identity for counting coupled transported substrates."""
    if participant.chebi_id is not None:
        return "chebi", participant.chebi_id
    if participant.smiles is not None:
        return "smiles", participant.smiles
    return "name", participant.name or ""


def normalized_transport_label_name(name: str) -> str:
    """Normalize a label participant name for transport direction matching."""
    normalized = " ".join(name.casefold().split())
    return re.sub(r"^\d+\s+", "", normalized)


def label_transport_directions_by_name(label: str) -> dict[str, set[Direction]]:
    """Return label-parsed transport directions keyed by normalized participant name."""
    if not label:
        return {}

    left_participants, right_participants = parse_reaction_label(label)
    right_locations_by_name: dict[str, set[str]] = {}
    for participant in right_participants:
        if participant.location is None:
            continue
        name = normalized_transport_label_name(participant.name)
        right_locations_by_name.setdefault(name, set()).add(participant.location)

    directions_by_name: dict[str, set[Direction]] = {}
    for participant in left_participants:
        if participant.location is None:
            continue
        name = normalized_transport_label_name(participant.name)
        for right_location in right_locations_by_name.get(name, set()):
            if participant.location == right_location:
                continue
            directions_by_name.setdefault(name, set()).add(
                (participant.location, right_location)
            )

    return directions_by_name


def format_transport_directions(directions: set[Direction]) -> str:
    """Render transport directions for classifier explanations."""
    return ", ".join(
        f"{from_location}->{to_location}"
        for from_location, to_location in sorted(directions)
    )


def transported_pair_descriptions(
    pairs: list[tuple[Participant, Participant]], limit: int = 5
) -> list[str]:
    """Return concise labels for transported participant pairs."""
    return [
        f"{left_participant.chebi_id or left_participant.name or left_participant.smiles or 'unknown'}: "
        f"{left_participant.location or 'unknown'}→{right_participant.location or 'unknown'}"
        for left_participant, right_participant in pairs[:limit]
    ]


def reactive_transported_pairs(
    reaction: Reaction,
) -> list[tuple[Participant, Participant]]:
    """Return transported pairs excluding ATPase-coupling spectators."""
    return [
        (left_participant, right_participant)
        for left_participant, right_participant in transported_pairs(reaction)
        if left_participant.chebi_id not in TRANSPORT_SPECTATOR_IDS
        and left_participant.chebi_id not in GENERIC_TRANSPORT_CARRIER_PLACEHOLDER_IDS
    ]


def coupled_transported_pairs(
    reaction: Reaction,
) -> list[tuple[Participant, Participant]]:
    """Return transported pairs, retaining H+ for coupled transport logic."""
    retained_spectators = TRANSPORT_SPECTATOR_IDS - {CHEBI_H_PLUS}
    return [
        (left_participant, right_participant)
        for left_participant, right_participant in transported_pairs(reaction)
        if left_participant.chebi_id not in retained_spectators
        and left_participant.chebi_id not in GENERIC_TRANSPORT_CARRIER_PLACEHOLDER_IDS
    ]


def has_hydron_translocation(reaction: Reaction) -> bool:
    """Return True when hydron appears on both sides with different locations."""
    return any(
        left_participant.chebi_id == CHEBI_H_PLUS
        and right_participant.chebi_id == CHEBI_H_PLUS
        for left_participant, right_participant in transported_pairs(reaction)
    )


def atom_count(participant: Participant, atomic_number: int) -> int:
    """Count atoms of one element in a participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)


def formal_charge(participant: Participant) -> int:
    """Return the total formal charge of a participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(atom.GetFormalCharge() for atom in mol.GetAtoms())


def is_inorganic_anion(participant: Participant) -> bool:
    """Return True for directly represented inorganic anions."""
    if participant.chebi_id == CHEBI_POLYPHOSPHATE:
        return True
    mol = participant.get_mol()
    if mol is None:
        return False
    return atom_count(participant, 6) == 0 and formal_charge(participant) < 0


def is_monoatomic_anion(participant: Participant) -> bool:
    """Return True for directly represented monoatomic anions."""
    if participant.chebi_id in KNOWN_MONOATOMIC_ANION_IDS:
        return True

    mol = participant.get_mol()
    if mol is None:
        return False

    heavy_atoms = [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1]
    return len(heavy_atoms) == 1 and formal_charge(participant) < 0


def is_inorganic_cation(participant: Participant) -> bool:
    """Return True for directly represented inorganic cations."""
    if participant.chebi_id in KNOWN_INORGANIC_CATION_IDS:
        return True

    mol = participant.get_mol()
    if mol is None:
        return False

    carbon_count = atom_count(participant, 6)
    charge = formal_charge(participant)
    return carbon_count == 0 and charge > 0


def is_metal_ion(participant: Participant) -> bool:
    """Return True for transported metal ions, excluding hydron and ammonium."""
    return is_inorganic_cation(participant) and participant.chebi_id not in {
        CHEBI_H_PLUS,
        CHEBI_NH4,
    }


def is_sodium_ion(participant: Participant) -> bool:
    """Return True for sodium ion."""
    return participant.chebi_id == CHEBI_SODIUM


def is_transition_metal_ion(participant: Participant) -> bool:
    """Return True for the supported transition-metal-like transported ions."""
    if participant.chebi_id in KNOWN_TRANSITION_METAL_IDS:
        return True
    mol = participant.get_mol()
    if mol is None:
        return False
    heavy_atoms = [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1]
    if len(heavy_atoms) != 1:
        return False
    return (
        heavy_atoms[0].GetAtomicNum() in TRANSITION_METAL_ATOMIC_NUMBERS
        and formal_charge(participant) > 0
    )


def is_neutral_l_amino_acid(participant: Participant) -> bool:
    """Return True for neutral alpha-amino-acid transporter substrates."""
    mol = participant.get_mol()
    if mol is None:
        return False
    if _is_explicit_d_amino_acid(participant):
        return False
    if not _has_non_ring_alpha_amino_acid_motif(participant):
        return False
    if any(atom.GetAtomicNum() not in {1, 6, 7, 8, 16} for atom in mol.GetAtoms()):
        return False
    if _count_pattern(participant, CARBOXYL_PATTERN) != 1:
        return False
    positively_charged_nitrogens = sum(
        1
        for atom in mol.GetAtoms()
        if atom.GetAtomicNum() == 7 and atom.GetFormalCharge() > 0
    )
    return positively_charged_nitrogens <= 1


def is_amino_acid_transport_substrate(participant: Participant) -> bool:
    """Return True for amino-acid transporter substrates."""
    if has_alpha_amino_acid_motif(participant):
        return True
    return _is_open_chain_aminocarboxylate(participant)


def is_amino_acid_or_peptide(participant: Participant) -> bool:
    """Return True for amino-acid and peptide-like transported substrates."""
    if participant.polymer_type in AMINO_PEPTIDE_POLYMER_TYPES:
        return True
    if participant.chebi_id in GENERIC_AMINO_PEPTIDE_IDS:
        return True

    mol = participant.get_mol()
    if mol is None:
        return False

    if any(atom.GetAtomicNum() not in {1, 6, 7, 8, 16} for atom in mol.GetAtoms()):
        return False

    carbon_count = atom_count(participant, 6)
    if carbon_count < 2:
        return False

    if has_alpha_amino_acid_motif(participant):
        return True

    if AMIDE_PATTERN is None:
        return False

    amide_count = len(mol.GetSubstructMatches(AMIDE_PATTERN))
    return amide_count > 0 and atom_count(participant, 7) >= 1


def is_supported_polar_amino_acid(participant: Participant) -> bool:
    """Return True for the supported polar amino-acid transporter substrates."""
    return participant.chebi_id in SUPPORTED_POLAR_AMINO_ACID_IDS


def is_carbohydrate_or_derivative(participant: Participant) -> bool:
    """Return True for carbohydrate-like transported substrates."""
    if participant.polymer_type in CARBOHYDRATE_POLYMER_TYPES:
        return True

    mol = participant.get_mol()
    if mol is None:
        return False

    carbon_count = atom_count(participant, 6)
    if carbon_count < 3:
        return False

    if participant.is_glycoside():
        return True

    if _is_open_chain_monosaccharide_like(participant, mol, carbon_count):
        return True

    if RING_OXYGEN_PATTERN is None:
        return False

    ring_oxygen_count = len(mol.GetSubstructMatches(RING_OXYGEN_PATTERN))
    hydroxyl_like = participant.has_moiety(Moiety.HYDROXYL)
    return ring_oxygen_count > 0 and hydroxyl_like and atom_count(participant, 7) == 0


def _is_open_chain_monosaccharide_like(
    participant: Participant,
    mol: Chem.Mol,
    carbon_count: int,
) -> bool:
    """Return True for acyclic aldose/ketose-like monosaccharides."""
    if carbon_count > 7:
        return False
    if any(atom_count(participant, atomic_number) for atomic_number in (7, 15, 16)):
        return False
    if any(atom.GetAtomicNum() not in {1, 6, 8} for atom in mol.GetAtoms()):
        return False
    if atom_count(participant, 8) < 4 or not participant.has_moiety(Moiety.HYDROXYL):
        return False
    if _count_pattern(participant, CARBOXYL_PATTERN) > 1:
        return False
    return CARBONYL_PATTERN is not None and mol.HasSubstructMatch(CARBONYL_PATTERN)


def is_carboxylic_acid_or_derivative(participant: Participant) -> bool:
    """Return True for concrete organic carboxylic acids or carboxylates."""
    mol = participant.get_mol()
    if mol is None:
        return False
    if not participant.has_moiety(Moiety.CARBOXYL):
        return False
    carbon_count = atom_count(participant, 6)
    if not 2 <= carbon_count <= 20:
        return False
    return all(atom.GetAtomicNum() in {1, 6, 7, 8, 16} for atom in mol.GetAtoms())


def is_dicarboxylic_acid(participant: Participant) -> bool:
    """Return True for small organic acids with exactly two carboxyl groups."""
    if not is_carboxylic_acid_or_derivative(participant):
        return False
    if _count_pattern(participant, CARBOXYL_PATTERN) != 2:
        return False

    mol = participant.get_mol()
    if mol is None:
        return False
    carbon_count = atom_count(participant, 6)
    if not 2 <= carbon_count <= 12:
        return False
    return all(atom.GetAtomicNum() in {1, 6, 7, 8, 16} for atom in mol.GetAtoms())


def is_sulfur_compound(participant: Participant) -> bool:
    """Return True for directly represented sulfur-containing compounds."""
    if participant.chebi_id == CHEBI_H_PLUS:
        return False
    return atom_count(participant, 16) > 0


def _count_pattern(participant: Participant, pattern: Chem.Mol | None) -> int:
    """Count SMARTS matches in one participant."""
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))


def has_alpha_amino_acid_motif(participant: Participant) -> bool:
    """Return True for an alpha-amino acid motif with an sp3 amino nitrogen."""
    mol = participant.get_mol()
    if mol is None or ALPHA_AMINO_ACID_PATTERN is None:
        return False
    return any(
        mol.GetAtomWithIdx(match[0]).GetHybridization() == Chem.HybridizationType.SP3
        for match in mol.GetSubstructMatches(ALPHA_AMINO_ACID_PATTERN)
    )


def _has_non_ring_alpha_amino_acid_motif(participant: Participant) -> bool:
    """Return True for neutral amino acids with an ordinary alpha amino group."""
    mol = participant.get_mol()
    if mol is None or ALPHA_AMINO_ACID_PATTERN is None:
        return False
    return any(
        mol.GetAtomWithIdx(match[0]).GetHybridization() == Chem.HybridizationType.SP3
        and not mol.GetAtomWithIdx(match[0]).IsInRing()
        for match in mol.GetSubstructMatches(ALPHA_AMINO_ACID_PATTERN)
    )


def _is_open_chain_aminocarboxylate(participant: Participant) -> bool:
    """Return True for small non-alpha aminocarboxylates such as GABA."""
    mol = participant.get_mol()
    if mol is None:
        return False
    if any(atom.IsInRing() for atom in mol.GetAtoms()):
        return False
    if any(atom.GetAtomicNum() not in {1, 6, 7, 8, 16} for atom in mol.GetAtoms()):
        return False
    if not 2 <= atom_count(participant, 6) <= 6:
        return False
    if _count_pattern(participant, CARBOXYL_PATTERN) < 1:
        return False
    return any(
        atom.GetAtomicNum() == 7 and not atom.IsInRing() and atom.GetTotalNumHs() > 0
        for atom in mol.GetAtoms()
    )


def _is_explicit_d_amino_acid(participant: Participant) -> bool:
    """Return True when the label explicitly names a D-amino acid."""
    name = (participant.name or "").strip().lower()
    return name.startswith("d-")
