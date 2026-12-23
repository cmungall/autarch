"""other carbon-carbon lyases."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.lipid_utils import (
    atom_count,
    carbon_count,
    count_pattern,
    nitrogen_count,
    oxygen_count,
    phosphate_count,
    sulfur_count,
)

CARBOXYL_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[OX1-,OX2H]")
CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
ALDEHYDE_PATTERN = Chem.MolFromSmarts("[CX3H1](=O)[#6]")
ALKENE_PATTERN = Chem.MolFromSmarts("[C;X3]=[C;X3]")
CYCLOBUTANE_PATTERN = Chem.MolFromSmarts("[#6]1-[#6]-[#6]-[#6]-1")
IMIDAZOLE_PATTERN = Chem.MolFromSmarts("c1ncc[nH,n]1")
AROMATIC_PATTERN = Chem.MolFromSmarts("[a]")

CHEBI_CO = "CHEBI:17245"
CHEBI_5_DEOXYADENOSINE = "CHEBI:17319"
CHEBI_FORMATE = "CHEBI:15740"
CHEBI_L_METHIONINE = "CHEBI:57844"
CHEBI_PYRUVATE = "CHEBI:15361"
CHEBI_P_CRESOL = "CHEBI:17847"
CHEBI_L_TYROSINE = "CHEBI:58315"
CHEBI_DEHYDROGLYCINE = "CHEBI:77846"
CHEBI_CYCLOBUTADITHYMIDINE_RESIDUE = "CHEBI:65263"
CHEBI_THYMIDINE_DIMER_RESIDUE = "CHEBI:139519"

SPECTATOR_IDS = {CHEBI_H_PLUS}
EXCLUDED_FUMARATE_ADDITION_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
}
EXCLUDED_AROMATIC_AMINO_ACID_ELIMINATION_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
}
AMMONIA_IDS = {CHEBI_NH3, CHEBI_NH4}
EXCLUDED_ALDEHYDE_DEFORMYLATION_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_NADH,
    CHEBI_NAD_PLUS,
    CHEBI_SAH,
    CHEBI_SAM,
}
EXCLUDED_KETOSE_PHOSPHATE_FORMATE_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
}
EXCLUDED_DNA_PHOTOLYASE_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
}
EXCLUDED_RADICAL_SAM_AIR_LYASE_IDS = {
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
}
EXCLUDED_RADICAL_SAM_TYROSINE_LYASE_IDS = {
    CHEBI_CO,
    CHEBI_CO2,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_FORMATE,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
}


class OtherCarbonCarbonLyases(ExplicitEcAggregate):
    """other carbon-carbon lyases."""

    EC_NUMBER_PREFIX = "4.1.99.-"
    CHILD_CLASSES = ()

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            _has_fumarate_aromatic_hydrocarbon_addition(reaction)
            or _has_aromatic_amino_acid_pyruvate_elimination(reaction)
            or _has_aldehyde_deformylating_oxygenase(reaction)
            or _has_ketose_phosphate_formate_cleavage(reaction)
            or _has_dna_photolyase_repair(reaction)
            or _has_radical_sam_tyrosine_lyase(reaction)
            or _has_radical_sam_air_lyase(reaction)
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check narrow EC 4.1.99 C-C lyase contexts."""
        if _has_fumarate_aromatic_hydrocarbon_addition(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: aromatic hydrocarbon addition "
                    "across fumarate to an alkylsuccinate"
                ),
            )

        if _has_aromatic_amino_acid_pyruvate_elimination(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: aromatic amino acid C-C "
                    "cleavage to aromatic product, pyruvate, and ammonia"
                ),
            )

        if _has_aldehyde_deformylating_oxygenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: aldehyde deformylation to "
                    "alkane plus formate"
                ),
            )

        if _has_ketose_phosphate_formate_cleavage(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: ketose phosphate C-C cleavage "
                    "to a smaller phosphate plus formate"
                ),
            )

        if _has_dna_photolyase_repair(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: DNA photolyase cleavage of a "
                    "cyclobutane pyrimidine dimer"
                ),
            )

        if _has_radical_sam_tyrosine_lyase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: radical-SAM tyrosine C-C "
                    "cleavage to p-cresol and dehydroglycine"
                ),
            )

        if _has_radical_sam_air_lyase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "other carbon-carbon lyase: radical-SAM AIR cleavage to "
                    "hydroxymethylpyrimidine phosphate, CO, and formate"
                ),
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported other carbon-carbon lyase context matched",
        )


def _has_fumarate_aromatic_hydrocarbon_addition(reaction: Reaction) -> bool:
    """Return true for reversible aromatic hydrocarbon addition to fumarate."""
    if any(
        participant.chebi_id in EXCLUDED_FUMARATE_ADDITION_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_core = _core_participants(reaction.left_participants)
    right_core = _core_participants(reaction.right_participants)
    return _matches_fumarate_addition(
        left_core, right_core
    ) or _matches_fumarate_addition(right_core, left_core)


def _has_aromatic_amino_acid_pyruvate_elimination(reaction: Reaction) -> bool:
    """Return true for tryptophanase/tyrosine phenol-lyase-like C-C cleavage."""
    if any(
        participant.chebi_id in EXCLUDED_AROMATIC_AMINO_ACID_ELIMINATION_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    left_core = _core_participants_excluding(
        reaction.left_participants,
        {CHEBI_H_PLUS, CHEBI_H2O},
    )
    right_core = _core_participants(reaction.right_participants)
    if len(left_core) != 1 or len(right_core) != 3:
        return False

    return (
        _is_aromatic_alpha_amino_acid(left_core[0])
        and any(_is_pyruvate_like(participant) for participant in right_core)
        and any(_is_ammonia_like(participant) for participant in right_core)
        and any(_is_aromatic_small_product(participant) for participant in right_core)
    )


def _has_aldehyde_deformylating_oxygenase(reaction: Reaction) -> bool:
    """Return true for aldehyde deformylation to alkane plus formate."""
    return _has_structural_aldehyde_deformylation(
        reaction
    ) or _has_generic_long_chain_aldehyde_deformylation_label(reaction)


def _has_ketose_phosphate_formate_cleavage(reaction: Reaction) -> bool:
    """Return true for ketose phosphate C-C cleavage to formate."""
    if any(
        participant.chebi_id in EXCLUDED_KETOSE_PHOSPHATE_FORMATE_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_core = _core_participants(reaction.left_participants)
    right_core = _core_participants(reaction.right_participants)
    if len(left_core) != 1 or len(right_core) != 2:
        return False
    if _atom_profile(left_core) != _atom_profile(right_core):
        return False

    phosphate_products = [
        participant
        for participant in right_core
        if participant.chebi_id != CHEBI_FORMATE
    ]
    return (
        len(phosphate_products) == 1
        and _is_c5_ketose_phosphate(left_core[0])
        and _is_c4_keto_phosphate(phosphate_products[0])
    )


def _has_dna_photolyase_repair(reaction: Reaction) -> bool:
    """Return true for DNA photolyase cyclobutane dimer repair."""
    if any(
        participant.chebi_id in EXCLUDED_DNA_PHOTOLYASE_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False
    if not _has_dna_context(reaction):
        return False

    left_core = _core_participants(reaction.left_participants)
    right_core = _core_participants(reaction.right_participants)
    return _matches_dna_photolyase_repair(
        left_core, right_core
    ) or _matches_dna_photolyase_repair(right_core, left_core)


def _has_radical_sam_tyrosine_lyase(reaction: Reaction) -> bool:
    """Return true for radical-SAM tyrosine cleavage to p-cresol."""
    if any(
        participant.chebi_id in EXCLUDED_RADICAL_SAM_TYROSINE_LYASE_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False
    if _participant_id_count(reaction.left_participants, CHEBI_SAM) != 1:
        return False
    if _participant_id_count(reaction.left_participants, CHEBI_NADPH) != 1:
        return False
    for required_product in (
        CHEBI_5_DEOXYADENOSINE,
        CHEBI_L_METHIONINE,
        CHEBI_NADP_PLUS,
    ):
        if _participant_id_count(reaction.right_participants, required_product) != 1:
            return False

    left_core = _core_participants_excluding(
        reaction.left_participants,
        {CHEBI_H_PLUS, CHEBI_SAM, CHEBI_NADPH},
    )
    right_core = _core_participants_excluding(
        reaction.right_participants,
        {
            CHEBI_H_PLUS,
            CHEBI_5_DEOXYADENOSINE,
            CHEBI_L_METHIONINE,
            CHEBI_NADP_PLUS,
        },
    )
    return (
        len(left_core) == 1
        and len(right_core) == 2
        and _atom_profile(_core_participants(reaction.left_participants))
        == _atom_profile(_core_participants(reaction.right_participants))
        and _is_tyrosine_like(left_core[0])
        and any(_is_dehydroglycine_like(participant) for participant in right_core)
        and any(_is_p_cresol_like(participant) for participant in right_core)
    )


def _has_radical_sam_air_lyase(reaction: Reaction) -> bool:
    """Return true for radical-SAM AIR lyase formate/CO chemistry."""
    if any(
        participant.chebi_id in EXCLUDED_RADICAL_SAM_AIR_LYASE_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False
    if _participant_id_count(reaction.left_participants, CHEBI_SAM) != 1:
        return False
    for required_product in (
        CHEBI_CO,
        CHEBI_5_DEOXYADENOSINE,
        CHEBI_FORMATE,
        CHEBI_L_METHIONINE,
    ):
        if _participant_id_count(reaction.right_participants, required_product) != 1:
            return False

    left_core = _core_participants_excluding(
        reaction.left_participants,
        {CHEBI_H_PLUS, CHEBI_SAM},
    )
    right_core = _core_participants_excluding(
        reaction.right_participants,
        {
            CHEBI_H_PLUS,
            CHEBI_CO,
            CHEBI_5_DEOXYADENOSINE,
            CHEBI_FORMATE,
            CHEBI_L_METHIONINE,
        },
    )
    return (
        len(left_core) == 1
        and len(right_core) == 1
        and _atom_profile(_core_participants(reaction.left_participants))
        == _atom_profile(_core_participants(reaction.right_participants))
        and _is_air_like(left_core[0])
        and _is_hydroxymethylpyrimidine_phosphate_like(right_core[0])
    )


def _matches_dna_photolyase_repair(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return true when a cyclobutane dimer residue reopens to thymidine dimer."""
    substrate_structures = _structured_participants(substrates)
    product_structures = _structured_participants(products)
    if len(substrate_structures) != 1 or len(product_structures) != 1:
        return False
    if _atom_profile(substrate_structures) != _atom_profile(product_structures):
        return False
    return _is_cyclobutadithymidine_residue(
        substrate_structures[0]
    ) and _is_repaired_thymidine_dimer_residue(product_structures[0])


def _has_structural_aldehyde_deformylation(reaction: Reaction) -> bool:
    """Return true for structured fatty aldehyde deformylating oxygenase rows."""
    if any(
        participant.chebi_id in EXCLUDED_ALDEHYDE_DEFORMYLATION_IDS
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False
    if not any(
        participant.chebi_id == CHEBI_O2 for participant in reaction.left_participants
    ):
        return False
    if _participant_id_count(reaction.left_participants, CHEBI_NADPH) < 1:
        return False
    if _participant_id_count(reaction.right_participants, CHEBI_NADP_PLUS) < 1:
        return False
    if not any(
        participant.chebi_id == CHEBI_FORMATE
        for participant in reaction.right_participants
    ):
        return False
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.right_participants
    ):
        return False

    left_core = _core_participants_excluding(
        reaction.left_participants,
        {CHEBI_H_PLUS, CHEBI_O2, CHEBI_NADPH},
    )
    right_core = _core_participants_excluding(
        reaction.right_participants,
        {CHEBI_H_PLUS, CHEBI_H2O, CHEBI_NADP_PLUS, CHEBI_FORMATE},
    )
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    aldehyde = left_core[0]
    alkane = right_core[0]
    return _is_fatty_aldehyde_like(aldehyde) and _is_alkane_like(
        alkane,
        carbon_count(aldehyde) - 1,
    )


def _has_generic_long_chain_aldehyde_deformylation_label(reaction: Reaction) -> bool:
    """Return true for generic long-chain aldehyde rows lacking full structures."""
    label = (reaction.label or "").casefold()
    required_terms = (
        "long-chain fatty aldehyde",
        "long-chain alkane",
        "formate",
        "nadph",
        "o2",
        "nadp",
        "h2o",
    )
    return all(term in label for term in required_terms) and "co2" not in label


def _matches_fumarate_addition(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return true when two substrates combine into one alkylsuccinate."""
    if len(substrates) != 2 or len(products) != 1:
        return False
    if _atom_profile(substrates) != _atom_profile(products):
        return False
    return (
        any(_is_fumarate_like(participant) for participant in substrates)
        and any(_is_aromatic_hydrocarbon(participant) for participant in substrates)
        and _is_aromatic_alkylsuccinate_like(products[0])
    )


def _core_participants(participants: list[Participant]) -> list[Participant]:
    """Remove proton bookkeeping from one reaction side."""
    return _core_participants_excluding(participants, SPECTATOR_IDS)


def _core_participants_excluding(
    participants: list[Participant],
    excluded_ids: set[str],
) -> list[Participant]:
    """Remove selected bookkeeping participants from one reaction side."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in excluded_ids
    ]


def _structured_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants with a usable molecule structure."""
    return [participant for participant in participants if participant.get_mol()]


def _atom_profile(participants: list[Participant]) -> tuple[int, ...]:
    """Return a stoichiometric heavy-atom profile for conserved additions."""
    return tuple(
        sum(
            atom_count(participant, atomic_number) * max(participant.count, 1)
            for participant in participants
        )
        for atomic_number in (6, 7, 8, 15, 16, 17, 35, 53)
    )


def _participant_id_count(participants: list[Participant], chebi_id: str) -> int:
    """Return stoichiometric count for participants with a ChEBI identifier."""
    return sum(
        max(participant.count, 1)
        for participant in participants
        if participant.chebi_id == chebi_id
    )


def _is_fumarate_like(participant: Participant) -> bool:
    """Return true for fumarate-like alkene dicarboxylates."""
    return (
        carbon_count(participant) == 4
        and oxygen_count(participant) == 4
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 2
        and count_pattern(participant, ALKENE_PATTERN) == 1
    )


def _is_aromatic_hydrocarbon(participant: Participant) -> bool:
    """Return true for aromatic hydrocarbons such as toluene."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return (
        carbon_count(participant) >= 6
        and count_pattern(participant, AROMATIC_PATTERN) > 0
        and all(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())
    )


def _is_aromatic_alkylsuccinate_like(participant: Participant) -> bool:
    """Return true for aromatic succinate adduct products."""
    return (
        carbon_count(participant) >= 8
        and oxygen_count(participant) == 4
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 2
        and count_pattern(participant, AROMATIC_PATTERN) > 0
        and count_pattern(participant, ALKENE_PATTERN) == 0
    )


def _is_fatty_aldehyde_like(participant: Participant) -> bool:
    """Return true for long-chain fatty aldehydes."""
    return (
        carbon_count(participant) >= 8
        and oxygen_count(participant) == 1
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, ALDEHYDE_PATTERN) >= 1
    )


def _is_alkane_like(participant: Participant, expected_carbon_count: int) -> bool:
    """Return true for a hydrocarbon alkane product with the expected length."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return (
        expected_carbon_count >= 7
        and carbon_count(participant) == expected_carbon_count
        and oxygen_count(participant) == 0
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and all(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())
    )


def _is_c5_ketose_phosphate(participant: Participant) -> bool:
    """Return true for a five-carbon ketose monophosphate."""
    return (
        carbon_count(participant) == 5
        and oxygen_count(participant) == 8
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 1
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, CARBONYL_PATTERN) >= 1
    )


def _is_c4_keto_phosphate(participant: Participant) -> bool:
    """Return true for a four-carbon keto monophosphate product."""
    return (
        carbon_count(participant) == 4
        and oxygen_count(participant) == 6
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 1
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, CARBONYL_PATTERN) >= 1
    )


def _has_dna_context(reaction: Reaction) -> bool:
    """Return true when labels expose a DNA polymer context."""
    text = " ".join(
        [
            reaction.label or "",
            *(
                participant.name or ""
                for participant in reaction.left_participants
                + reaction.right_participants
            ),
        ]
    ).casefold()
    return "dna" in text


def _is_cyclobutadithymidine_residue(participant: Participant) -> bool:
    """Return true for a cyclobutane-linked thymidine dimer residue."""
    return participant.chebi_id == CHEBI_CYCLOBUTADITHYMIDINE_RESIDUE or (
        _has_thymidine_dimer_residue_profile(participant)
        and count_pattern(participant, CYCLOBUTANE_PATTERN) >= 1
        and count_pattern(participant, AROMATIC_PATTERN) == 0
    )


def _is_repaired_thymidine_dimer_residue(participant: Participant) -> bool:
    """Return true for the reopened aromatic thymidine dimer residue."""
    return participant.chebi_id == CHEBI_THYMIDINE_DIMER_RESIDUE or (
        _has_thymidine_dimer_residue_profile(participant)
        and count_pattern(participant, CYCLOBUTANE_PATTERN) == 0
        and count_pattern(participant, AROMATIC_PATTERN) >= 6
    )


def _has_thymidine_dimer_residue_profile(participant: Participant) -> bool:
    """Return true for a diphosphorylated thymidine dimer residue skeleton."""
    return (
        carbon_count(participant) == 20
        and oxygen_count(participant) == 14
        and nitrogen_count(participant) == 4
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 2
    )


def _is_air_like(participant: Participant) -> bool:
    """Return true for 5-aminoimidazole ribonucleotide substrate shape."""
    return (
        carbon_count(participant) == 8
        and oxygen_count(participant) == 7
        and nitrogen_count(participant) == 3
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 1
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, IMIDAZOLE_PATTERN) >= 1
    )


def _is_tyrosine_like(participant: Participant) -> bool:
    """Return true for tyrosine by identifier or aromatic amino-acid shape."""
    return participant.chebi_id == CHEBI_L_TYROSINE or (
        carbon_count(participant) == 9
        and oxygen_count(participant) == 3
        and nitrogen_count(participant) == 1
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 1
        and count_pattern(participant, AROMATIC_PATTERN) >= 6
    )


def _is_dehydroglycine_like(participant: Participant) -> bool:
    """Return true for dehydroglycine/iminoacetate product shape."""
    return participant.chebi_id == CHEBI_DEHYDROGLYCINE or (
        carbon_count(participant) == 2
        and oxygen_count(participant) == 2
        and nitrogen_count(participant) == 1
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 1
        and count_pattern(participant, AROMATIC_PATTERN) == 0
    )


def _is_p_cresol_like(participant: Participant) -> bool:
    """Return true for p-cresol/methylphenol aromatic product shape."""
    return participant.chebi_id == CHEBI_P_CRESOL or (
        carbon_count(participant) == 7
        and oxygen_count(participant) == 1
        and nitrogen_count(participant) == 0
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, AROMATIC_PATTERN) >= 6
    )


def _is_hydroxymethylpyrimidine_phosphate_like(participant: Participant) -> bool:
    """Return true for hydroxymethylpyrimidine phosphate product shape."""
    return (
        carbon_count(participant) == 6
        and oxygen_count(participant) == 4
        and nitrogen_count(participant) == 3
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 1
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, AROMATIC_PATTERN) >= 6
    )


def _is_aromatic_alpha_amino_acid(participant: Participant) -> bool:
    """Return true for aromatic amino acids that can cleave to pyruvate."""
    return (
        carbon_count(participant) >= 8
        and oxygen_count(participant) >= 2
        and nitrogen_count(participant) >= 1
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 1
        and count_pattern(participant, AROMATIC_PATTERN) > 0
    )


def _is_pyruvate_like(participant: Participant) -> bool:
    """Return true for pyruvate by identifier or oxocarboxylate shape."""
    return participant.chebi_id == CHEBI_PYRUVATE or (
        carbon_count(participant) == 3
        and oxygen_count(participant) == 3
        and count_pattern(participant, CARBOXYL_PATTERN) == 1
        and count_pattern(participant, CARBONYL_PATTERN) >= 2
    )


def _is_ammonia_like(participant: Participant) -> bool:
    """Return true for free ammonia/ammonium products."""
    return participant.chebi_id in AMMONIA_IDS


def _is_aromatic_small_product(participant: Participant) -> bool:
    """Return true for indole/phenol-like aromatic leaving products."""
    return (
        carbon_count(participant) >= 6
        and oxygen_count(participant) <= 1
        and nitrogen_count(participant) <= 1
        and sulfur_count(participant) == 0
        and phosphate_count(participant) == 0
        and count_pattern(participant, CARBOXYL_PATTERN) == 0
        and count_pattern(participant, AROMATIC_PATTERN) > 0
    )
