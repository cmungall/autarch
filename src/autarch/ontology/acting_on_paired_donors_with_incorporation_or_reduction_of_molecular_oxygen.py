"""acting on paired donors with incorporation or reduction of molecular oxygen."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_CO2,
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
    CHEBI_O2,
)
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_miscellaneous import (
    ActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenMiscellaneous,
)
from autarch.ontology.acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_with_2_oxoglutarate_as_one_donor_and_the_other_dehydrogenated import (
    ActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenWith2OxoglutarateAsOneDonorAndTheOtherDehydrogenated,
)
from autarch.ontology.homomethionine_n_monooxygenase import HomomethionineNMonooxygenase
from autarch.ontology.limonene_12_monooxygenase import Limonene12Monooxygenase
from autarch.ontology.methylxanthine_n1_demethylase import MethylxanthineN1Demethylase
from autarch.ontology.methylxanthine_n3_demethylase import MethylxanthineN3Demethylase
from autarch.ontology.monocyclic_monoterpene_ketone_monooxygenase import (
    MonocyclicMonoterpeneKetoneMonooxygenase,
)
from autarch.ontology.nitroarene_dioxygenase import NitroareneDioxygenase
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_nadh_or_nadph_as_one_donor_and_incorporation_of_one_atom_of_oxygen import (
    OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenNADHOrNADPHAsOneDonorAndIncorporationOfOneAtomOfOxygen,
)
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_nadh_or_nadph_as_one_donor_and_incorporation_of_two_atoms_of_oxygen_into_one_donor import (
    OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenNADHOrNADPHAsOneDonorAndIncorporationOfTwoAtomsOfOxygenIntoOneDonor,
)
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_reduced_flavin_or_flavoprotein_as_one_donor_and_incorporation_of_one_atom_of_oxygen import (
    OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenReducedFlavinOrFlavoproteinAsOneDonorAndIncorporationOfOneAtomOfOxygen,
)
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen_reduced_iron_sulfur_protein_as_one_donor_and_incorporation_of_one_atom_of_oxygen import (
    OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenReducedIronSulfurProteinAsOneDonorAndIncorporationOfOneAtomOfOxygen,
)
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_oxidation_of_a_pair_of_donors_resulting_in_the_reduction_of_molecular_oxygen_to_two_molecules_of_water import (
    OxidoreductaseActingOnPairedDonorsWithOxidationOfAPairOfDonorsResultingInTheReductionOfMolecularOxygenToTwoMoleculesOfWater,
)
from autarch.ontology.squalene_monooxygenase import SqualeneMonooxygenase
from autarch.ontology.two_oxoglutarate_dependent_dioxygenase import (
    TwoOxoglutarateDependentDioxygenase,
)
from autarch.ontology.vitamin_d3_24_hydroxylase import VitaminD324Hydroxylase

CHEBI_TETRAHYDROBIOPTERIN = "CHEBI:59560"
CHEBI_4A_HYDROXY_TETRAHYDROBIOPTERIN = "CHEBI:15642"
CHEBI_DIHYDROBIOPTERIN = "CHEBI:43120"
CHEBI_ASCORBATE = "CHEBI:38290"
CHEBI_MONODEHYDROASCORBATE = "CHEBI:59513"
CHEBI_DEHYDROASCORBATE = "CHEBI:58539"
CHEBI_NITRITE = "CHEBI:16301"
CHEBI_LATIA_LUCIFERIN = "CHEBI:17269"
CHEBI_OXIDIZED_LATIA_LUCIFERIN = "CHEBI:18015"

GENERIC_AH2_DONOR_CHEBIS = {"CHEBI:17499", "CHEBI:13193"}
GENERIC_REDUCED_DONOR_CHEBIS = {"CHEBI:17499"}
GENERIC_OXIDIZED_DONOR_CHEBIS = {"CHEBI:13193"}
GENERIC_DONOR_SMILES = {"*", "[H]*[H]"}
PAIRED_DONOR_SPECTATOR_CHEBIS = {
    CHEBI_O2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_H2O2,
    CHEBI_CO2,
    CHEBI_NITRITE,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NAD_PLUS,
    CHEBI_NADP_PLUS,
    CHEBI_FADH2,
    CHEBI_FMNH2,
    CHEBI_FAD,
    CHEBI_FMN,
    CHEBI_TETRAHYDROBIOPTERIN,
    CHEBI_4A_HYDROXY_TETRAHYDROBIOPTERIN,
    CHEBI_DIHYDROBIOPTERIN,
    CHEBI_ASCORBATE,
    CHEBI_MONODEHYDROASCORBATE,
    CHEBI_DEHYDROASCORBATE,
}


class ActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen(
    ExplicitEcAggregate
):
    """acting on paired donors with incorporation or reduction of molecular oxygen."""

    EC_NUMBER_PREFIX = "1.14.-.-"
    CHILD_CLASSES = (
        HomomethionineNMonooxygenase,
        Limonene12Monooxygenase,
        MethylxanthineN1Demethylase,
        MethylxanthineN3Demethylase,
        MonocyclicMonoterpeneKetoneMonooxygenase,
        NitroareneDioxygenase,
        SqualeneMonooxygenase,
        VitaminD324Hydroxylase,
        ActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenMiscellaneous,
        ActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenWith2OxoglutarateAsOneDonorAndTheOtherDehydrogenated,
        OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenNADHOrNADPHAsOneDonorAndIncorporationOfOneAtomOfOxygen,
        OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenNADHOrNADPHAsOneDonorAndIncorporationOfTwoAtomsOfOxygenIntoOneDonor,
        OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenReducedFlavinOrFlavoproteinAsOneDonorAndIncorporationOfOneAtomOfOxygen,
        OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygenReducedIronSulfurProteinAsOneDonorAndIncorporationOfOneAtomOfOxygen,
        OxidoreductaseActingOnPairedDonorsWithOxidationOfAPairOfDonorsResultingInTheReductionOfMolecularOxygenToTwoMoleculesOfWater,
        TwoOxoglutarateDependentDioxygenase,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify explicit children plus broad paired-donor oxygenase surfaces."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_generic_ah2_a_oxygenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Paired-donor oxygenase: generic AH2/A donor pair with O2 "
                    "and oxygenated organic product"
                ),
            )

        if _has_tetrahydrobiopterin_oxygenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Paired-donor oxygenase: tetrahydrobiopterin donor with O2 "
                    "and hydroxylated organic product"
                ),
            )

        if _has_ascorbate_oxygenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Paired-donor oxygenase: ascorbate donor with O2 and "
                    "oxygenated organic product"
                ),
            )

        if _has_nadph_aromatic_leaving_group_oxygenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Paired-donor oxygenase: NAD(P)H donor with O2 and "
                    "aromatic CO2/nitrite leaving-group oxygenation"
                ),
            )

        return child_result


def _has_generic_ah2_a_oxygenase(reaction: Reaction) -> bool:
    """Return True for generic AH2/A paired-donor oxygenations."""
    for substrates, products in _orientations(reaction):
        if not _has_chebi(substrates, CHEBI_O2):
            continue
        if _has_chebi(products, CHEBI_H2O2):
            continue
        if not (
            _has_generic_reduced_acceptor(substrates)
            and _has_generic_oxidized_acceptor(products)
        ):
            continue
        if _has_oxygenated_organic_pair(substrates, products):
            return True
        if _has_latia_luciferin_oxygenation(substrates, products):
            return True
    return False


def _has_tetrahydrobiopterin_oxygenase(reaction: Reaction) -> bool:
    """Return True for tetrahydrobiopterin-dependent oxygenations."""
    pterin_products = {
        CHEBI_4A_HYDROXY_TETRAHYDROBIOPTERIN,
        CHEBI_DIHYDROBIOPTERIN,
    }
    for substrates, products in _orientations(reaction):
        if not _has_chebi(substrates, CHEBI_O2):
            continue
        if _has_chebi(products, CHEBI_H2O2):
            continue
        if not _has_chebi(substrates, CHEBI_TETRAHYDROBIOPTERIN):
            continue
        if not _has_any_chebi(products, pterin_products):
            continue
        if _has_oxygenated_organic_pair(substrates, products):
            return True
    return False


def _has_ascorbate_oxygenase(reaction: Reaction) -> bool:
    """Return True for ascorbate-dependent paired-donor oxygenations."""
    ascorbate_products = {CHEBI_MONODEHYDROASCORBATE, CHEBI_DEHYDROASCORBATE}
    for substrates, products in _orientations(reaction):
        if not _has_chebi(substrates, CHEBI_O2):
            continue
        if _has_chebi(products, CHEBI_H2O2):
            continue
        if not _has_chebi(substrates, CHEBI_ASCORBATE):
            continue
        if not _has_any_chebi(products, ascorbate_products):
            continue
        if _has_oxygenated_organic_pair(substrates, products):
            return True
    return False


def _has_nadph_aromatic_leaving_group_oxygenase(reaction: Reaction) -> bool:
    """Return True for NAD(P)H aromatic oxygenases releasing CO2 or nitrite."""
    leaving_products = {CHEBI_CO2, CHEBI_NITRITE}
    for substrates, products in _orientations(reaction):
        if not _has_chebi(substrates, CHEBI_O2):
            continue
        if not _has_chebi(products, CHEBI_H2O):
            continue
        if _has_chebi(products, CHEBI_H2O2):
            continue
        if not _has_nadph_redox_pair(substrates, products):
            continue
        if not _has_any_chebi(products, leaving_products):
            continue
        if _has_aromatic_leaving_group_pair(substrates, products):
            return True
    return False


def _has_aromatic_leaving_group_pair(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    substrate_candidates = [
        participant
        for participant in _substantive_organic_participants(substrates)
        if _has_aromatic_atom(participant)
    ]
    if not substrate_candidates:
        return False

    if _has_chebi(products, CHEBI_CO2):
        product_candidates = [
            participant
            for participant in _substantive_organic_participants(products)
            if _has_aromatic_atom(participant)
        ]
    else:
        product_candidates = [
            participant
            for participant in _substantive_organic_participants(products)
            if _has_aromatic_atom(participant) or _has_ring(participant)
        ]

    return any(
        _atom_count(product, 6) >= _atom_count(substrate, 6) - 2
        for substrate in substrate_candidates
        for product in product_candidates
    )


def _has_nadph_redox_pair(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        _has_chebi(substrates, CHEBI_NADH) and _has_chebi(products, CHEBI_NAD_PLUS)
    ) or (_has_chebi(substrates, CHEBI_NADPH) and _has_chebi(products, CHEBI_NADP_PLUS))


def _orientations(
    reaction: Reaction,
) -> tuple[tuple[list[Participant], list[Participant]], ...]:
    return (
        (reaction.left_participants, reaction.right_participants),
        (reaction.right_participants, reaction.left_participants),
    )


def _has_oxygenated_organic_pair(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True when a product keeps the carbon skeleton and gains oxygen."""
    for substrate in _substantive_organic_participants(substrates):
        for product in _substantive_organic_participants(products):
            if _atom_count(product, 6) != _atom_count(substrate, 6):
                continue
            if _atom_count(product, 8) > _atom_count(substrate, 8):
                return True
    return False


def _substantive_organic_participants(
    participants: list[Participant],
) -> list[Participant]:
    substantive: list[Participant] = []
    for participant in participants:
        if participant.chebi_id in PAIRED_DONOR_SPECTATOR_CHEBIS:
            continue
        if participant.chebi_id in GENERIC_AH2_DONOR_CHEBIS:
            continue
        if participant.smiles in GENERIC_DONOR_SMILES:
            continue
        if _atom_count(participant, 6) == 0:
            continue
        substantive.append(participant)
    return substantive


def _has_latia_luciferin_oxygenation(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for the ChEBI-defined Latia luciferin oxygenation pair."""
    return _has_chebi(substrates, CHEBI_LATIA_LUCIFERIN) and _has_chebi(
        products,
        CHEBI_OXIDIZED_LATIA_LUCIFERIN,
    )


def _has_generic_reduced_acceptor(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id in GENERIC_REDUCED_DONOR_CHEBIS
        or participant.smiles == "[H]*[H]"
        for participant in participants
    )


def _has_generic_oxidized_acceptor(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id in GENERIC_OXIDIZED_DONOR_CHEBIS
        or participant.smiles == "*"
        for participant in participants
    )


def _has_chebi(participants: list[Participant], chebi_id: str) -> bool:
    return any(participant.chebi_id == chebi_id for participant in participants)


def _has_any_chebi(participants: list[Participant], chebi_ids: set[str]) -> bool:
    return any(participant.chebi_id in chebi_ids for participant in participants)


def _atom_count(participant: Participant, atomic_num: int) -> int:
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_num)


def _has_aromatic_atom(participant: Participant) -> bool:
    mol = participant.get_mol()
    if mol is None:
        return False
    return any(atom.GetIsAromatic() for atom in mol.GetAtoms())


def _has_ring(participant: Participant) -> bool:
    mol = participant.get_mol()
    if mol is None:
        return False
    return mol.GetRingInfo().NumRings() > 0
