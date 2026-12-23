"""hydro-lyase.

Catalysis of the cleavage of a carbon-oxygen bond by elimination of water.
"""

from __future__ import annotations

from collections.abc import Callable

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import is_aldehyde, is_carboxylic_acid
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_DIPHOSPHATE,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_FMN,
    CHEBI_FMNH2,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.adp_dependent_nadh_or_nadph_hydrate_dehydratase import (
    ADPDependentNADHOrNADPHHydrateDehydratase,
)
from autarch.ontology.atp_dependent_nadh_or_nadph_hydrate_dehydratase import (
    ATPDependentNADHOrNADPHHydrateDehydratase,
)
from autarch.ontology.carbonate_dehydratase import CarbonateDehydratase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.glycerol_dehydratase import GlycerolDehydratase
from autarch.ontology.lipid_utils import carbon_count, nitrogen_count
from autarch.ontology.prephenate_dehydratase import PrephenateDehydratase
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.three_hydroxyacyl_coa_dehydratase import (
    ThreeHydroxyacylCoADehydratase,
)

_HYDROXY_SMARTS = Chem.MolFromSmarts("[OX2H]")
_HYDROPEROXIDE_SMARTS = Chem.MolFromSmarts("[OX2H][OX2]")
_EPOXIDE_SMARTS = Chem.MolFromSmarts("[OX2r3]1[#6r3][#6r3]1")
_ALKENE_SMARTS = Chem.MolFromSmarts("[CX3]=[CX3]")
_ALKYNE_SMARTS = Chem.MolFromSmarts("[CX2]#[CX2]")
_CARBONYL_SMARTS = Chem.MolFromSmarts("[CX3]=[OX1]")
_NITRILE_SMARTS = Chem.MolFromSmarts("[CX2]#[NX1]")
_IMINE_SMARTS = Chem.MolFromSmarts("[CX3]=[NX2,NX1]")
_OXIME_SMARTS = Chem.MolFromSmarts("[OX2][NX2]=[CX3]")
_CARBOXYLATE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2,OX1-]")
_SPECTATOR_CHEBIS = {CHEBI_H2O, CHEBI_H_PLUS}
_BALANCED_DEHYDRATION_EXCLUDED_CHEBIS = {
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_FMN,
    CHEBI_FMNH2,
    CHEBI_H2O2,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
}
CHEBI_L_SERINE = "CHEBI:33384"
CHEBI_METHYLAMMONIUM = "CHEBI:59338"
CHEBI_BICARBONATE = "CHEBI:17544"
CHEBI_CYANATE = "CHEBI:29195"


class HydroLyase(ReactionClass):
    """hydro-lyase.

    Catalysis of the cleavage of a carbon-oxygen bond by elimination of water.
    """

    GO_ID = "GO:0016836"
    EC_NUMBER_PREFIX = "4.2.1.-"
    CHILD_CLASSES = (
        ThreeHydroxyacylCoADehydratase,
        GlycerolDehydratase,
        PrephenateDehydratase,
        ATPDependentNADHOrNADPHHydrateDehydratase,
        ADPDependentNADHOrNADPHHydrateDehydratase,
        CarbonateDehydratase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(
            reaction, cls.CHILD_CLASSES
        ) or _has_water_on_exactly_one_side(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Hydro-lyase",
        )
        if child_result.is_member:
            return child_result

        if _has_coa_thioester_dehydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: CoA thioester dehydration to an unsaturated product",
            )

        if _has_coa_thioester_dehydration_context(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: CoA thioester hydration/dehydration pattern in reverse reaction orientation",
            )

        if _has_dehydration_context(
            reaction.left_participants, reaction.right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: water elimination with hydroxyl loss and increased unsaturation",
            )

        if _has_balanced_water_elimination_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: balanced water elimination with dehydration-associated structural change",
            )

        if _has_serine_beta_replacement_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: L-serine beta-replacement/dehydrating condensation forms a substituted amino acid and water",
            )

        if _has_aromatic_amino_alcohol_dehydratase_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: aromatic amino alcohol dehydrates to an aldehyde with amine release",
            )

        if _has_hydroxy_polycarboxylate_isomerization_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: hydroxy polycarboxylate rearrangement via dehydration and rehydration",
            )

        if _has_cyanate_hydratase_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: cyanate hydratase small-inorganic decomposition to ammonium and carbon dioxide",
            )

        if _has_aromatizing_decarboxylating_dehydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: aromatizing decarboxylating dehydration to an aromatic acid product",
            )

        if _has_acyclic_dicarboxylate_decarboxylating_dehydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: acyclic dicarboxylate decarboxylating dehydration to an oxo acid",
            )

        if _has_amino_oxo_acid_dimerizing_dehydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: dimerizing dehydration of amino oxo acid substrates to a nitrogen heterocycle",
            )

        if _has_ribose_phosphate_uracil_condensation_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: ribose phosphate and uracil dehydrating condensation to pseudouridylate",
            )

        if _has_polyhydroxy_aromatic_ether_hydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: water-coupled ring opening of a polyhydroxy aromatic ether",
            )

        if _has_enol_dienoate_hydration_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: hydration of an enol dienoate to a hydroxy carbonyl carboxylate",
            )

        if _has_dehydration_context(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hydro-lyase: hydration/dehydration pattern in reverse reaction orientation",
            )

        return child_result


def _has_water_on_exactly_one_side(reaction: Reaction) -> bool:
    return _has_water(reaction.left_participants) != _has_water(
        reaction.right_participants
    )


def _has_water(participants: list[Participant]) -> bool:
    return any(participant.chebi_id == CHEBI_H2O for participant in participants)


def _water_count(participants: list[Participant]) -> int:
    return _chebi_count(participants, CHEBI_H2O)


def _chebi_count(participants: list[Participant], chebi_id: str) -> int:
    """Return the stoichiometric count for participants with a ChEBI identifier."""
    return sum(
        participant.count
        for participant in participants
        if participant.chebi_id == chebi_id
    )


def _has_dehydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    if not _has_water(product_participants) or _has_water(substrate_participants):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 1 or len(products) != 1:
        return False
    return any(
        _looks_like_dehydrated_pair(substrate, product)
        for substrate in substrates
        for product in products
    )


def _substantive_participants(participants: list[Participant]) -> list[Participant]:
    return [
        participant
        for participant in participants
        if participant.chebi_id not in _SPECTATOR_CHEBIS
        and not _is_generic_placeholder(participant)
    ]


def _is_generic_placeholder(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return name in {"generic polymer", "cysteine-containing protein"}


def _looks_like_dehydrated_pair(substrate: Participant, product: Participant) -> bool:
    if _has_lactone_context(substrate, product):
        return False

    if _has_coa_context([substrate, product]):
        return False

    if _has_large_ring_unfolding_boundary([substrate], [product]):
        return False

    if _looks_like_dehydrated_name_pair(substrate, product):
        return True

    substrate_mol = substrate.get_mol()
    product_mol = product.get_mol()
    if substrate_mol is not None and product_mol is not None:
        substrate_hydroxyl = _count_matches(substrate_mol, _HYDROXY_SMARTS)
        product_hydroxyl = _count_matches(product_mol, _HYDROXY_SMARTS)
        if substrate_hydroxyl <= product_hydroxyl:
            return False
        return _unsaturation_count(product_mol) > _unsaturation_count(substrate_mol)

    return _looks_like_dehydrated_name_pair(substrate, product)


def _has_balanced_water_elimination_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for atom-balanced dehydration beyond simple OH/alkene pairs."""
    water_count = _water_count(product_participants)
    if water_count == 0 or _has_water(substrate_participants):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 1 or len(products) != 1:
        return False

    if _has_balanced_dehydration_excluded_cofactor(substrates + products):
        return False

    if _has_coa_context([*substrates, *products]):
        return False

    if any(
        _has_lactone_context(substrate, product)
        for substrate in substrates
        for product in products
    ):
        return False

    if _has_oxime_to_nitrile_context(substrates, products):
        return False

    if _has_hydroperoxide_to_epoxide_context(substrates, products):
        return False

    if not _has_balanced_oxygen_loss(substrates, products, water_count):
        return False

    if _has_large_ring_unfolding_boundary(substrates, products):
        return False

    return _has_dehydration_feature_gain(substrates, products)


def _has_balanced_oxygen_loss(
    substrates: list[Participant],
    products: list[Participant],
    water_count: int,
) -> bool:
    substrate_counts = _heavy_element_counts(substrates)
    product_counts = _heavy_element_counts(products)
    if substrate_counts is None or product_counts is None:
        return False

    atom_nums = set(substrate_counts) | set(product_counts)
    for atom_num in atom_nums:
        substrate_count = substrate_counts.get(atom_num, 0)
        product_count = product_counts.get(atom_num, 0)
        if atom_num == 8:
            if substrate_count != product_count + water_count:
                return False
        elif substrate_count != product_count:
            return False
    return substrate_counts.get(8, 0) > product_counts.get(8, 0)


def _heavy_element_counts(participants: list[Participant]) -> dict[int, int] | None:
    counts: dict[int, int] = {}
    for participant in participants:
        mol = participant.get_mol()
        if mol is None:
            return None
        coefficient = max(participant.count, 1)
        for atom in mol.GetAtoms():
            atom_num = atom.GetAtomicNum()
            if atom_num == 1:
                continue
            counts[atom_num] = counts.get(atom_num, 0) + coefficient
    return counts


def _has_dehydration_feature_gain(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        _feature_total(products, _unsaturation_count)
        > _feature_total(substrates, _unsaturation_count)
        or _feature_total(products, _triple_bond_count)
        > _feature_total(substrates, _triple_bond_count)
        or _feature_total(products, _ring_count)
        > _feature_total(substrates, _ring_count)
        or _feature_total(products, _aromatic_atom_count)
        > _feature_total(substrates, _aromatic_atom_count)
    )


def _feature_total(
    participants: list[Participant],
    counter: Callable[[Chem.Mol], int],
) -> int:
    total = 0
    for participant in participants:
        mol = participant.get_mol()
        if mol is None:
            continue
        total += counter(mol) * max(participant.count, 1)
    return total


def _ring_count(mol: Chem.Mol) -> int:
    return mol.GetRingInfo().NumRings()


def _aromatic_atom_count(mol: Chem.Mol) -> int:
    return sum(1 for atom in mol.GetAtoms() if atom.GetIsAromatic())


def _triple_bond_count(mol: Chem.Mol) -> int:
    return _count_matches(mol, _ALKYNE_SMARTS) + _count_matches(mol, _NITRILE_SMARTS)


def _has_coa_context(participants: list[Participant]) -> bool:
    return any(
        "coa" in (participant.name or "").casefold() or participant.is_thioester()
        for participant in participants
    )


def _has_coa_thioester_dehydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for hydroxyacyl-CoA dehydration to an unsaturated CoA thioester."""
    if not _has_water(product_participants) or _has_water(substrate_participants):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if _has_betaine_coa_boundary([substrate, product]):
        return False
    if not (_is_coa_thioester_like(substrate) and _is_coa_thioester_like(product)):
        return False
    if _looks_like_coa_dehydrated_name_pair(substrate, product):
        return True
    if not _has_balanced_oxygen_loss([substrate], [product], water_count=1):
        return False
    substrate_mol = substrate.get_mol()
    product_mol = product.get_mol()
    if substrate_mol is None or product_mol is None:
        return False
    return _participant_pattern_count(
        substrate, _HYDROXY_SMARTS
    ) > _participant_pattern_count(product, _HYDROXY_SMARTS) and _unsaturation_count(
        product_mol
    ) > _unsaturation_count(substrate_mol)


def _is_coa_thioester_like(participant: Participant) -> bool:
    """Return True for concrete or named CoA thioester participants."""
    return participant.is_thioester() or "coa" in (participant.name or "").casefold()


def _has_betaine_coa_boundary(participants: list[Participant]) -> bool:
    """Reject the carnitinyl/crotonobetainyl CoA-transferase GO boundary."""
    boundary_terms = ("carnitinyl", "crotonobetainyl", "betainyl")
    return any(
        any(term in (participant.name or "").casefold() for term in boundary_terms)
        for participant in participants
    )


def _looks_like_coa_dehydrated_name_pair(
    substrate: Participant,
    product: Participant,
) -> bool:
    """Return True for named hydroxyacyl-CoA to unsaturated-CoA dehydration."""
    substrate_name = (substrate.name or "").casefold()
    product_name = (product.name or "").casefold()
    if "coa" not in substrate_name or "coa" not in product_name:
        return False
    if not any(term in substrate_name for term in ("hydroxy", "citramalyl")):
        return False
    return any(
        term in product_name
        for term in (
            "acryloyl",
            "butenoyl",
            "dien",
            "enedioyl",
            "enoyl",
            "glutaconyl",
            "itaconyl",
        )
    )


def _participant_pattern_count(
    participant: Participant, pattern: Chem.Mol | None
) -> int:
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return _count_matches(mol, pattern) * max(participant.count, 1)


def _has_oxime_to_nitrile_context(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    has_oxime = any(
        "oxime" in (participant.name or "").casefold()
        or _participant_has_pattern(participant, _OXIME_SMARTS)
        for participant in substrates
    )
    has_nitrile = any(
        any(
            term in (participant.name or "").casefold()
            for term in ("nitrile", "cyanide")
        )
        or _participant_has_pattern(participant, _NITRILE_SMARTS)
        for participant in products
    )
    return has_oxime and has_nitrile


def _has_hydroperoxide_to_epoxide_context(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for adjacent C20 hydroperoxide rearrangement to epoxide."""
    return any(
        _participant_has_pattern(participant, _HYDROPEROXIDE_SMARTS)
        and carbon_count(participant) == 20
        for participant in substrates
    ) and any(
        _participant_has_pattern(participant, _EPOXIDE_SMARTS)
        and carbon_count(participant) == 20
        for participant in products
    )


def _participant_has_pattern(
    participant: Participant,
    pattern: Chem.Mol | None,
) -> bool:
    mol = participant.get_mol()
    return mol is not None and pattern is not None and mol.HasSubstructMatch(pattern)


def _has_balanced_dehydration_excluded_cofactor(
    participants: list[Participant],
) -> bool:
    return any(
        participant.chebi_id in _BALANCED_DEHYDRATION_EXCLUDED_CHEBIS
        for participant in participants
    )


def _has_large_ring_unfolding_boundary(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    substrate_carbons = _atom_total(substrates, 6)
    if substrate_carbons < 25 or substrate_carbons != _atom_total(products, 6):
        return False
    return _feature_total(substrates, _ring_count) > _feature_total(
        products, _ring_count
    )


def _atom_total(participants: list[Participant], atom_num: int) -> int:
    total = 0
    for participant in participants:
        mol = participant.get_mol()
        if mol is None:
            continue
        total += sum(
            1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atom_num
        ) * max(participant.count, 1)
    return total


def _has_serine_beta_replacement_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for L-serine dehydrating condensation with a second acceptor."""
    if not _has_water(product_participants) or _has_water(substrate_participants):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) < 2:
        return False
    if not any(_is_l_serine(participant) for participant in substrates):
        return False
    return any(_looks_like_substituted_amino_acid(product) for product in products)


def _has_aromatic_amino_alcohol_dehydratase_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for octopamine/synephrine-like amino alcohol dehydratases."""
    if _has_water(substrate_participants) or _has_water(product_participants):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = [
        participant
        for participant in _substantive_participants(product_participants)
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    if len(substrates) != 1 or len(products) != 2:
        return False

    substrate = substrates[0]
    if _participant_pattern_count(
        substrate, _HYDROXY_SMARTS
    ) == 0 or not _is_aromatic_participant(substrate):
        return False

    amine_products = [
        participant for participant in products if _is_small_amine(participant)
    ]
    aldehyde_products = [
        participant
        for participant in products
        if _is_aldehyde_product(participant) and _is_aromatic_participant(participant)
    ]
    if len(amine_products) != 1 or len(aldehyde_products) != 1:
        return False

    amine = amine_products[0]
    aldehyde = aldehyde_products[0]
    return (
        carbon_count(substrate) == carbon_count(aldehyde) + carbon_count(amine)
        and nitrogen_count(substrate) == nitrogen_count(amine)
        and nitrogen_count(aldehyde) == 0
    )


def _has_hydroxy_polycarboxylate_isomerization_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for aconitase/isopropylmalate net dehydration-rehydration."""
    if _has_water(substrate_participants) or _has_water(product_participants):
        return False

    substrates = [
        participant
        for participant in _substantive_participants(substrate_participants)
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    products = [
        participant
        for participant in _substantive_participants(product_participants)
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if not _has_only_carbon_and_oxygen(substrate) or not _has_only_carbon_and_oxygen(
        product
    ):
        return False
    if _heavy_element_counts([substrate]) != _heavy_element_counts([product]):
        return False
    if carbon_count(substrate) not in {6, 7}:
        return False
    if (
        _participant_pattern_count(substrate, _CARBOXYLATE_SMARTS) < 2
        or _participant_pattern_count(product, _CARBOXYLATE_SMARTS) < 2
    ):
        return False
    if (
        _participant_pattern_count(substrate, _HYDROXY_SMARTS) == 0
        or _participant_pattern_count(product, _HYDROXY_SMARTS) == 0
    ):
        return False
    return _connectivity_smiles(substrate) != _connectivity_smiles(product)


def _has_aromatizing_decarboxylating_dehydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for arogenate/prephenate-like decarboxylating dehydration."""
    if (
        _has_water(substrate_participants)
        or not _has_water(product_participants)
        or _water_count(product_participants) != 1
        or _chebi_count(substrate_participants, CHEBI_CO2) != 0
        or _chebi_count(product_participants, CHEBI_CO2) != 1
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = [
        participant
        for participant in _substantive_participants(product_participants)
        if participant.chebi_id != CHEBI_CO2
    ]
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if _has_coa_context([substrate, product]):
        return False

    coproducts = [
        participant
        for participant in product_participants
        if participant.chebi_id in {CHEBI_CO2, CHEBI_H2O}
    ]
    if _heavy_element_counts([substrate]) != _heavy_element_counts(
        [product, *coproducts]
    ):
        return False

    substrate_mol = substrate.get_mol()
    product_mol = product.get_mol()
    if substrate_mol is None or product_mol is None:
        return False
    if _ring_count(substrate_mol) != 1 or _ring_count(product_mol) != 1:
        return False
    if (
        _aromatic_atom_count(substrate_mol) != 0
        or _aromatic_atom_count(product_mol) < 6
    ):
        return False
    if _participant_pattern_count(substrate, _HYDROXY_SMARTS) == 0:
        return False
    if (
        _participant_pattern_count(substrate, _CARBOXYLATE_SMARTS) < 2
        or _participant_pattern_count(product, _CARBOXYLATE_SMARTS) == 0
    ):
        return False
    return carbon_count(substrate) == carbon_count(product) + 1 and nitrogen_count(
        substrate
    ) == nitrogen_count(product)


def _has_cyanate_hydratase_context(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    """Return True for the cyanate hydratase inorganic stoichiometry."""
    return _has_cyanate_hydratase_orientation(
        left_participants,
        right_participants,
    ) or _has_cyanate_hydratase_orientation(
        right_participants,
        left_participants,
    )


def _has_cyanate_hydratase_orientation(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for cyanate + bicarbonate + hydron to ammonium + CO2."""
    return (
        _chebi_count(substrate_participants, CHEBI_CYANATE) == 1
        and _chebi_count(substrate_participants, CHEBI_BICARBONATE) == 1
        and _chebi_count(substrate_participants, CHEBI_H_PLUS) == 3
        and _has_only_chebis(
            substrate_participants,
            {CHEBI_CYANATE, CHEBI_BICARBONATE, CHEBI_H_PLUS},
        )
        and _chebi_count(product_participants, CHEBI_NH4) == 1
        and _chebi_count(product_participants, CHEBI_CO2) == 2
        and _has_only_chebis(product_participants, {CHEBI_NH4, CHEBI_CO2})
    )


def _has_only_chebis(
    participants: list[Participant],
    chebi_ids: set[str],
) -> bool:
    """Return True when every participant belongs to the allowed ChEBI set."""
    return all(participant.chebi_id in chebi_ids for participant in participants)


def _has_acyclic_dicarboxylate_decarboxylating_dehydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for short sugar-acid decarboxylating dehydrations."""
    if (
        _has_water(substrate_participants)
        or not _has_water(product_participants)
        or _water_count(product_participants) != 1
        or _chebi_count(substrate_participants, CHEBI_CO2) != 0
        or _chebi_count(product_participants, CHEBI_CO2) != 1
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = [
        participant
        for participant in _substantive_participants(product_participants)
        if participant.chebi_id != CHEBI_CO2
    ]
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if _has_coa_context([substrate, product]):
        return False
    if not _has_only_carbon_and_oxygen(substrate) or not _has_only_carbon_and_oxygen(
        product
    ):
        return False

    coproducts = [
        participant
        for participant in product_participants
        if participant.chebi_id in {CHEBI_CO2, CHEBI_H2O}
    ]
    if _heavy_element_counts([substrate]) != _heavy_element_counts(
        [product, *coproducts]
    ):
        return False
    if _feature_total([substrate, product], _ring_count) != 0:
        return False
    if _feature_total([substrate, product], _aromatic_atom_count) != 0:
        return False
    if carbon_count(substrate) != carbon_count(product) + 1:
        return False
    if not 4 <= carbon_count(product) <= 6:
        return False
    if (
        _participant_pattern_count(substrate, _CARBOXYLATE_SMARTS) < 2
        or _participant_pattern_count(product, _CARBOXYLATE_SMARTS) != 1
    ):
        return False
    if _participant_pattern_count(
        substrate, _HYDROXY_SMARTS
    ) <= _participant_pattern_count(product, _HYDROXY_SMARTS):
        return False
    return _is_aldehyde_product(product)


def _has_amino_oxo_acid_dimerizing_dehydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for porphobilinogen-synthase-like dimerizing dehydration."""
    if (
        _has_water(substrate_participants)
        or not _has_water(product_participants)
        or _water_count(product_participants) != 2
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 2 or len(products) != 1:
        return False

    product = products[0]
    if not _is_same_connectivity_pair(substrates):
        return False
    if _has_coa_context([*substrates, product]):
        return False

    water_products = [
        participant
        for participant in product_participants
        if participant.chebi_id == CHEBI_H2O
    ]
    if _heavy_element_counts(substrates) != _heavy_element_counts(
        [product, *water_products]
    ):
        return False
    if any(carbon_count(substrate) != 5 for substrate in substrates):
        return False
    if carbon_count(product) != 10:
        return False

    substrate_nitrogens = sum(nitrogen_count(substrate) for substrate in substrates)
    if substrate_nitrogens != 2 or nitrogen_count(product) != substrate_nitrogens:
        return False
    if _feature_total(substrates, _ring_count) != 0:
        return False
    if _feature_total([product], _ring_count) != 1:
        return False
    if (
        sum(
            _participant_pattern_count(substrate, _CARBOXYLATE_SMARTS)
            for substrate in substrates
        )
        != 2
    ):
        return False
    return _participant_pattern_count(product, _CARBOXYLATE_SMARTS) == 2


def _is_same_connectivity_pair(participants: list[Participant]) -> bool:
    """Return True when two structured participants have the same connectivity."""
    if len(participants) != 2:
        return False
    connectivity = {_connectivity_smiles(participant) for participant in participants}
    return None not in connectivity and len(connectivity) == 1


def _has_ribose_phosphate_uracil_condensation_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for pseudouridylate-synthase-like dehydrating condensation."""
    if (
        _has_water(substrate_participants)
        or not _has_water(product_participants)
        or _water_count(product_participants) != 1
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 2 or len(products) != 1:
        return False
    if _has_coa_context([*substrates, *products]):
        return False

    water_products = [
        participant
        for participant in product_participants
        if participant.chebi_id == CHEBI_H2O
    ]
    if _heavy_element_counts(substrates) != _heavy_element_counts(
        [products[0], *water_products]
    ):
        return False
    if not any(_is_ribose_phosphate_participant(substrate) for substrate in substrates):
        return False
    if not any(_is_uracil_like_participant(substrate) for substrate in substrates):
        return False
    return _is_pseudouridylate_product(products[0])


def _is_ribose_phosphate_participant(participant: Participant) -> bool:
    """Return True for a structured ribose-phosphate-like substrate."""
    return (
        _has_only_heavy_atoms(participant, {6, 8, 15})
        and carbon_count(participant) == 5
        and _participant_atom_count(participant, 15) == 1
        and _participant_atom_count(participant, 8) >= 7
        and _feature_total([participant], _ring_count) == 1
    )


def _is_uracil_like_participant(participant: Participant) -> bool:
    """Return True for a structured uracil-like pyrimidinedione substrate."""
    return (
        _has_only_heavy_atoms(participant, {6, 7, 8})
        and carbon_count(participant) == 4
        and nitrogen_count(participant) == 2
        and _participant_atom_count(participant, 8) == 2
        and _feature_total([participant], _ring_count) == 1
    )


def _is_pseudouridylate_product(participant: Participant) -> bool:
    """Return True for a structured pseudouridylate-like product."""
    return (
        _has_only_heavy_atoms(participant, {6, 7, 8, 15})
        and carbon_count(participant) == 9
        and nitrogen_count(participant) == 2
        and _participant_atom_count(participant, 15) == 1
        and _feature_total([participant], _ring_count) == 2
    )


def _has_polyhydroxy_aromatic_ether_hydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for polyhydroxy aromatic ether ring-opening hydration."""
    if (
        not _has_water(substrate_participants)
        or _has_water(product_participants)
        or _water_count(substrate_participants) != 1
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if _has_coa_context([substrate, product]):
        return False
    if not _has_only_carbon_and_oxygen(substrate) or not _has_only_carbon_and_oxygen(
        product
    ):
        return False
    if not _has_hydration_oxygen_gain(substrate, product):
        return False
    if carbon_count(substrate) != carbon_count(product):
        return False
    if not 12 <= carbon_count(substrate) <= 20:
        return False

    substrate_rings = _feature_total([substrate], _ring_count)
    product_rings = _feature_total([product], _ring_count)
    if substrate_rings != product_rings + 1 or product_rings < 2:
        return False

    substrate_aromatic_atoms = _feature_total([substrate], _aromatic_atom_count)
    product_aromatic_atoms = _feature_total([product], _aromatic_atom_count)
    if substrate_aromatic_atoms != product_aromatic_atoms:
        return False
    if substrate_aromatic_atoms < 10:
        return False
    if _participant_pattern_count(substrate, _HYDROXY_SMARTS) < 1:
        return False
    if _participant_pattern_count(product, _HYDROXY_SMARTS) < 3:
        return False
    if _participant_pattern_count(
        product, _HYDROXY_SMARTS
    ) <= _participant_pattern_count(substrate, _HYDROXY_SMARTS):
        return False
    return (
        _participant_pattern_count(substrate, _CARBONYL_SMARTS) == 0
        and _participant_pattern_count(product, _CARBONYL_SMARTS) == 0
    )


def _has_enol_dienoate_hydration_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    """Return True for hydration-direction enol dienoate hydro-lyase rows."""
    if (
        not _has_water(substrate_participants)
        or _has_water(product_participants)
        or _water_count(substrate_participants) != 1
    ):
        return False

    substrates = _substantive_participants(substrate_participants)
    products = _substantive_participants(product_participants)
    if len(substrates) != 1 or len(products) != 1:
        return False

    substrate = substrates[0]
    product = products[0]
    if _has_coa_context([substrate, product]):
        return False
    if not _has_only_carbon_and_oxygen(substrate) or not _has_only_carbon_and_oxygen(
        product
    ):
        return False
    if not _has_hydration_oxygen_gain(substrate, product):
        return False
    if carbon_count(substrate) != carbon_count(product):
        return False
    if not 4 <= carbon_count(substrate) <= 8:
        return False
    if _feature_total([substrate, product], _ring_count) != 0:
        return False
    if _feature_total([substrate, product], _aromatic_atom_count) != 0:
        return False
    if (
        _participant_pattern_count(substrate, _CARBOXYLATE_SMARTS) == 0
        or _participant_pattern_count(product, _CARBOXYLATE_SMARTS) == 0
    ):
        return False
    if _participant_pattern_count(substrate, _ALKENE_SMARTS) < 2:
        return False
    if _participant_pattern_count(product, _ALKENE_SMARTS) != 0:
        return False
    if _participant_pattern_count(
        product, _CARBONYL_SMARTS
    ) <= _participant_pattern_count(substrate, _CARBONYL_SMARTS):
        return False
    return _participant_pattern_count(product, _HYDROXY_SMARTS) > 0


def _has_hydration_oxygen_gain(substrate: Participant, product: Participant) -> bool:
    """Return True when product heavy atoms equal substrate plus one oxygen."""
    substrate_counts = _heavy_element_counts([substrate])
    product_counts = _heavy_element_counts([product])
    if substrate_counts is None or product_counts is None:
        return False

    atom_nums = set(substrate_counts) | set(product_counts)
    for atom_num in atom_nums:
        substrate_count = substrate_counts.get(atom_num, 0)
        product_count = product_counts.get(atom_num, 0)
        if atom_num == 8:
            if product_count != substrate_count + 1:
                return False
        elif product_count != substrate_count:
            return False
    return product_counts.get(8, 0) > substrate_counts.get(8, 0)


def _has_only_carbon_and_oxygen(participant: Participant) -> bool:
    """Return True when a structured participant has only C/O heavy atoms."""
    return _has_only_heavy_atoms(participant, {6, 8})


def _has_only_heavy_atoms(participant: Participant, atom_nums: set[int]) -> bool:
    """Return True when a structured participant has only allowed heavy atoms."""
    mol = participant.get_mol()
    return mol is not None and all(
        atom.GetAtomicNum() in atom_nums for atom in mol.GetAtoms()
    )


def _participant_atom_count(participant: Participant, atom_num: int) -> int:
    """Return the heavy atom count for one participant."""
    return _atom_total([participant], atom_num)


def _connectivity_smiles(participant: Participant) -> str | None:
    """Return a stereochemistry-free canonical SMILES for connectivity checks."""
    mol = participant.get_mol()
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def _is_l_serine(participant: Participant) -> bool:
    """Return True for cached L-serine participants."""
    return (
        participant.chebi_id == CHEBI_L_SERINE
        or "l-serine" in (participant.name or "").casefold()
    )


def _looks_like_substituted_amino_acid(participant: Participant) -> bool:
    """Return True for non-serine amino-acid products larger than serine."""
    if _is_l_serine(participant):
        return False
    if not participant.smiles:
        return False
    return (
        carbon_count(participant) > 3
        and nitrogen_count(participant) > 0
        and is_carboxylic_acid(participant.smiles, participant.chebi_id)
    )


def _is_small_amine(participant: Participant) -> bool:
    """Return True for the small amines released by amino alcohol dehydratases."""
    name = (participant.name or "").casefold()
    return participant.chebi_id in {
        CHEBI_NH3,
        CHEBI_NH4,
        CHEBI_METHYLAMMONIUM,
    } or name in {"methylamine", "methylammonium"}


def _is_aldehyde_product(participant: Participant) -> bool:
    """Return True for explicit aldehyde products."""
    return bool(
        participant.smiles and is_aldehyde(participant.smiles, participant.chebi_id)
    )


def _is_aromatic_participant(participant: Participant) -> bool:
    """Return True when the participant has an aromatic scaffold."""
    mol = participant.get_mol()
    return mol is not None and _aromatic_atom_count(mol) > 0


def _unsaturation_count(mol: Chem.Mol) -> int:
    return (
        _count_matches(mol, _ALKENE_SMARTS)
        + _count_matches(mol, _ALKYNE_SMARTS)
        + _count_matches(mol, _CARBONYL_SMARTS)
        + _count_matches(mol, _NITRILE_SMARTS)
        + _count_matches(mol, _IMINE_SMARTS)
    )


def _count_matches(mol: Chem.Mol, pattern: Chem.Mol | None) -> int:
    if pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))


def _looks_like_dehydrated_name_pair(
    substrate: Participant, product: Participant
) -> bool:
    substrate_name = (substrate.name or "").lower()
    product_name = (product.name or "").lower()
    if any(term in substrate_name for term in ("amide", "asparagine")) and any(
        term in product_name for term in ("nitrile", "cyanide", "cyano", "isocyanide")
    ):
        return True
    if "urea" in substrate_name and "cyanamide" in product_name:
        return True
    if not any(term in substrate_name for term in ("hydroxy", "hydrate", "diol")):
        return False
    return any(
        term in product_name
        for term in (
            "dehydro",
            "deoxy",
            "enoyl",
            " enoate",
            " ene",
            "dien",
            "nitrile",
            "cyanide",
            "cyano",
            "pyrroline",
        )
    )


def _has_lactone_context(substrate: Participant, product: Participant) -> bool:
    text = f"{substrate.name or ''} {product.name or ''}".lower()
    return "lactone" in text
