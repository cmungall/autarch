"""transferring alkyl or aryl groups other than methyl groups."""

from collections.abc import Callable

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
    CHEBI_SAM,
)
from autarch.ontology.biochemical_context_utils import is_amino_acid_like, is_trna_like
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.lipid_utils import (
    carbon_count,
    count_pattern,
    nitrogen_count,
    phosphate_count,
)
from autarch.ontology.corrinoid_adenosyltransferase import CorrinoidAdenosyltransferase
from autarch.ontology.prenyltransferase import Prenyltransferase


CHEBI_ACETATE = "CHEBI:30089"
CHEBI_ALT_PHOSPHATE = "CHEBI:16838"
CHEBI_PHOSPHATE_3_MINUS = "CHEBI:18367"
CHEBI_SUCCINATE = "CHEBI:30031"
CHEBI_DECARBOXYLATED_SAM = "CHEBI:57443"
CHEBI_METHYLTHIOADENOSINE = "CHEBI:17509"
CHEBI_PHOSPHOENOLPYRUVATE = "CHEBI:58702"
CHEBI_PYRUVATE = "CHEBI:15361"
CHEBI_PUTRESCINE = "CHEBI:326268"
CHEBI_SPERMIDINE = "CHEBI:57834"
CHEBI_HOMOSPERMIDINE = "CHEBI:57811"
CHEBI_TRIMETHYLENEDIAMINE = "CHEBI:57484"
CHEBI_DEOXYHYPUSINE_PROTEIN = "CHEBI:82657"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_SELENOMETHIONINE = "CHEBI:62621"
CHEBI_ADENOSYLSELENOMETHIONINE = "CHEBI:62227"
CHEBI_FLUORIDE = "CHEBI:17051"
CHEBI_FLUOROADENOSINE = "CHEBI:12060"
CHEBI_PYRIDINE = "CHEBI:16227"
CHEBI_THIAMINE = "CHEBI:18385"
CHEBI_HETEROPYRITHIAMINE = "CHEBI:11222"
CHEBI_HYDROXYETHYL_METHYLTHIAZOLE = "CHEBI:17957"
CHEBI_DIMETHYL_RIBITYL_LUMAZINE = "CHEBI:58201"
CHEBI_RIBITYLAMINO_URACIL = "CHEBI:15934"
CHEBI_RIBOFLAVIN = "CHEBI:57986"
CHEBI_PORPHOBILINOGEN = "CHEBI:58126"
CHEBI_HYDROXYMETHYLBILANE = "CHEBI:57845"
CHEBI_CARBOXYVINYL_OXYBENZOATE = "CHEBI:76981"
CHEBI_AMINODEOXYFUTALOSINE = "CHEBI:64286"
CHEBI_HYDROGENCARBONATE = "CHEBI:17544"
CHEBI_LONG_CHAIN_FATTY_ALCOHOL = "CHEBI:17135"
CHEBI_ACYLGLYCERONE_PHOSPHATE = "CHEBI:57534"
CHEBI_ALKYLGLYCERONE_PHOSPHATE = "CHEBI:73315"
CHEBI_LONG_CHAIN_FATTY_ACID = "CHEBI:57560"

_CARBONYL_SMARTS = Chem.MolFromSmarts("[CX3]=[OX1]")

ACTIVATED_AMINO_ACID_DONORS = {
    "CHEBI:57524",  # O-phosphonato-L-serine(2-)
    "CHEBI:57661",  # O-succinyl-L-homoserinate(1-)
    "CHEBI:57716",  # O-acetyl-L-homoserine zwitterion
    "CHEBI:58340",  # O-acetyl-L-serine zwitterion
    "CHEBI:78551",  # O-phospho-L-seryl-tRNA(Cys)
}
ACTIVATED_AMINO_ACID_DONOR_MARKERS = (
    "o-acetyl-l-serine",
    "o-acetyl-l-homoserine",
    "o-phospho-l-serine",
    "o-phosphonato-l-serine",
    "o-succinyl-l-homoserine",
    "o-phospho-l-seryl-trna",
)
ACTIVATED_AMINO_ACID_LEAVING_GROUPS = {
    CHEBI_ACETATE,
    CHEBI_PHOSPHATE,
    CHEBI_ALT_PHOSPHATE,
    CHEBI_PHOSPHATE_3_MINUS,
    CHEBI_SUCCINATE,
}
ADENOSYL_AMINOPROPYL_DONORS = {
    CHEBI_SAM,
    CHEBI_DECARBOXYLATED_SAM,
}

DONOR_NAME_MARKERS = (
    "s-adenosyl-l-methionine",
    "s-adenosylmethioninamine",
    "s-adenosylmethioninaminium",
    "s-adenosyl 3-(methylsulfanyl)propylamine",
    "s-adenosyl 3-(methylthio)propylamine",
)

METHYLTHIOADENOSINE_MARKERS = (
    "s-methyl-5'-thioadenosine",
    "5'-s-methyl-5'-thioadenosine",
    "5'-methylthioadenosine",
    "methylthioadenosine",
)

AMINOPROPYL_PRODUCT_MARKERS = (
    "aminopropyl",
    "carboxypropyl",
    "spermidine",
    "spermine",
)


class TransferringAlkylOrArylGroupsOtherThanMethylGroups(ExplicitEcAggregate):
    """transferring alkyl or aryl groups other than methyl groups."""

    EC_NUMBER_PREFIX = "2.5.-.-"
    CHILD_CLASSES = (
        CorrinoidAdenosyltransferase,
        Prenyltransferase,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_aminopropyl_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "SAM/MTA aminopropyl-transfer context: adenosyl donor is "
                    "converted to methylthioadenosine while the acceptor gains "
                    "an aminopropyl or aminocarboxypropyl group"
                ),
            )

        if _has_sam_mta_self_condensation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "SAM/MTA self-condensation context: multiple SAM donors "
                    "form a nitrogen-rich alkylated product while releasing "
                    "multiple methylthioadenosine molecules"
                ),
            )

        if _has_sam_fluoride_adenosylation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "SAM fluoride adenosylation: fluoride displaces "
                    "methionine from SAM to form 5'-deoxy-5'-fluoroadenosine"
                ),
            )

        if _has_thiamine_pyridinyl_exchange_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Thiamine pyridinyl exchange: pyridine replaces the "
                    "thiazole moiety of thiamine to form heteropyrithiamine"
                ),
            )

        if _has_riboflavin_synthase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Riboflavin synthase condensation: two ribityllumazine "
                    "substrates form riboflavin and ribitylamino uracil"
                ),
            )

        if _has_porphobilinogen_deaminase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Porphobilinogen deaminase condensation: four "
                    "porphobilinogen molecules form hydroxymethylbilane with "
                    "ammonium release"
                ),
            )

        if _has_aminodeoxyfutalosine_synthase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Aminodeoxyfutalosine synthase context: SAM, water, and "
                    "carboxyvinyl-oxybenzoate form aminodeoxyfutalosine with "
                    "hydrogencarbonate and methionine release"
                ),
            )

        if _has_alkylglycerone_phosphate_synthase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Alkylglycerone-phosphate synthase context: a long-chain "
                    "fatty alcohol replaces the acyl group of acylglycerone "
                    "phosphate to form alkylglycerone phosphate and fatty acid"
                ),
            )

        if _has_activated_amino_acid_substitution_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Activated serine/homoserine substitution: an "
                    "O-acyl/O-phospho amino-acid donor releases acetate, "
                    "phosphate, or succinate while an acceptor is incorporated "
                    "into an amino-acid product"
                ),
            )

        if _has_pep_carboxyvinyl_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "PEP carboxyvinyl-transfer context: phosphoenolpyruvate "
                    "is consumed with phosphate release while a non-water "
                    "acceptor gains a three-carbon carboxyvinyl unit"
                ),
            )

        if _has_polyamine_aminobutyl_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Polyamine aminobutyl-transfer context: putrescine or "
                    "spermidine is converted into homospermidine or protein "
                    "deoxyhypusine with ammonium or propane-1,3-diamine release"
                ),
            )

        if _has_organic_diphosphate_coupling_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Organic diphosphate coupling: a carbon-bearing "
                    "diphosphate donor and acceptor form a combined product "
                    "with diphosphate release"
                ),
            )

        if _has_atp_methionine_adenosylation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "ATP methionine adenosylation: ATP and water convert "
                    "methionine or selenomethionine into an adenosylated "
                    "sulfur/selenium amino acid with phosphate and "
                    "diphosphate release"
                ),
            )

        if _has_small_carbonyl_phosphate_condensation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Small carbonyl-phosphate condensation: a C3/C4 "
                    "carbonyl phosphate donor and one acceptor form a combined "
                    "product with orthophosphate release"
                ),
            )

        return child_result


def _has_aminopropyl_transfer_context(reaction: Reaction) -> bool:
    return _has_forward_aminopropyl_transfer(
        reaction.left_participants,
        reaction.right_participants,
    ) or _label_describes_forward_aminopropyl_transfer(reaction.label or "")


def _has_forward_aminopropyl_transfer(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    return _has_named_aminopropyl_transfer(
        left_participants, right_participants
    ) or _has_structural_sam_mta_chain_transfer(
        left_participants,
        right_participants,
    )


def _has_named_aminopropyl_transfer(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    """Return True when names expose the transferred aminopropyl group."""
    return (
        _has_adenosyl_aminopropyl_donor(left_participants)
        and _has_methylthioadenosine(right_participants)
        and _has_aminopropyl_product_context(right_participants)
    )


def _has_structural_sam_mta_chain_transfer(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    """Return True when SAM/MTA chemistry shows a C3+ chain transfer."""
    if not _has_adenosyl_aminopropyl_donor(left_participants):
        return False
    if not _has_methylthioadenosine(right_participants):
        return False

    acceptors = [
        participant
        for participant in left_participants
        if not _is_adenosyl_aminopropyl_donor(participant)
        and participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    products = [
        participant
        for participant in right_participants
        if not _is_methylthioadenosine(participant)
        and participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    return any(
        carbon_count(product) >= carbon_count(acceptor) + 3
        for acceptor in acceptors
        for product in products
    )


def _has_sam_mta_self_condensation_context(reaction: Reaction) -> bool:
    """Return True when multiple SAM donors self-condense with MTA release."""
    left_core = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    donors = [
        participant
        for participant in left_core
        if _is_adenosyl_aminopropyl_donor(participant)
    ]
    external_acceptors = [
        participant
        for participant in left_core
        if not _is_adenosyl_aminopropyl_donor(participant)
        and carbon_count(participant) > 0
    ]
    methylthioadenosines = [
        participant
        for participant in reaction.right_participants
        if _is_methylthioadenosine(participant)
    ]
    products = [
        participant
        for participant in reaction.right_participants
        if not _is_methylthioadenosine(participant)
        and participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    return (
        len(donors) >= 2
        and not external_acceptors
        and len(methylthioadenosines) >= 2
        and any(
            carbon_count(product) >= 9 and nitrogen_count(product) >= 3
            for product in products
        )
    )


def _has_sam_fluoride_adenosylation_context(reaction: Reaction) -> bool:
    """Return True for SAM-dependent adenosyl fluoride formation."""
    return (
        any(_is_sam(participant) for participant in reaction.left_participants)
        and any(_is_fluoride(participant) for participant in reaction.left_participants)
        and any(
            _is_fluoroadenosine(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_methionine(participant) for participant in reaction.right_participants
        )
    )


def _has_thiamine_pyridinyl_exchange_context(reaction: Reaction) -> bool:
    """Return True for pyridine exchange onto the thiamine pyrimidinyl group."""
    return (
        _has_participant(reaction.left_participants, CHEBI_PYRIDINE, "pyridine")
        and _has_participant(reaction.left_participants, CHEBI_THIAMINE, "thiamine")
        and _has_participant(
            reaction.right_participants,
            CHEBI_HETEROPYRITHIAMINE,
            "heteropyrithiamine",
            "pyridinium",
        )
        and _has_participant(
            reaction.right_participants,
            CHEBI_HYDROXYETHYL_METHYLTHIAZOLE,
            "hydroxyethyl",
            "methylthiazole",
        )
    )


def _has_riboflavin_synthase_context(reaction: Reaction) -> bool:
    """Return True for ribityllumazine disproportionation to riboflavin."""
    lumazine_count = sum(
        max(participant.count, 1)
        for participant in reaction.left_participants
        if _is_dimethyl_ribityl_lumazine(participant)
    )
    return (
        lumazine_count >= 2
        and any(
            _is_ribitylamino_uracil(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_riboflavin(participant) for participant in reaction.right_participants
        )
    )


def _has_porphobilinogen_deaminase_context(reaction: Reaction) -> bool:
    """Return True for porphobilinogen tetrapyrrole chain formation."""
    return (
        _participant_stoich_count(reaction.left_participants, _is_porphobilinogen) >= 4
        and any(
            _is_hydroxymethylbilane(participant)
            for participant in reaction.right_participants
        )
        and _participant_stoich_count(reaction.right_participants, _is_ammonium) >= 4
    )


def _has_aminodeoxyfutalosine_synthase_context(reaction: Reaction) -> bool:
    """Return True for the SAM-dependent aminodeoxyfutalosine synthase step."""
    return (
        any(_is_sam(participant) for participant in reaction.left_participants)
        and any(_is_water(participant) for participant in reaction.left_participants)
        and any(
            _is_carboxyvinyl_oxybenzoate(participant)
            for participant in reaction.left_participants
        )
        and any(
            _is_aminodeoxyfutalosine(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_hydrogencarbonate(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_methionine(participant) for participant in reaction.right_participants
        )
    )


def _has_alkylglycerone_phosphate_synthase_context(reaction: Reaction) -> bool:
    """Return True for ether-lipid alkylglycerone phosphate formation."""
    return (
        any(
            _is_long_chain_fatty_alcohol(participant)
            for participant in reaction.left_participants
        )
        and any(
            _is_acylglycerone_phosphate(participant)
            for participant in reaction.left_participants
        )
        and any(
            _is_alkylglycerone_phosphate(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_long_chain_fatty_acid(participant)
            for participant in reaction.right_participants
        )
    )


def _label_describes_forward_aminopropyl_transfer(label: str) -> bool:
    if "=" not in label:
        return False

    left_text, right_text = (part.lower() for part in label.split("=", 1))
    return (
        _has_donor_text(left_text)
        and _has_methylthioadenosine_text(right_text)
        and _has_aminopropyl_text(right_text)
    )


def _has_activated_amino_acid_substitution_context(reaction: Reaction) -> bool:
    """Return True for EC 2.5 beta/gamma replacement of activated amino acids."""
    participants = reaction.left_participants + reaction.right_participants
    if "seleno" in " ".join(
        _participant_text(participant) for participant in participants
    ):
        return False

    if not any(
        _is_activated_amino_acid_donor(participant)
        for participant in reaction.left_participants
    ):
        return False

    if not any(
        _is_activated_amino_acid_leaving_group(participant)
        for participant in reaction.right_participants
    ):
        return False

    if not any(
        _is_external_substitution_acceptor(participant)
        for participant in reaction.left_participants
    ):
        return False

    return any(
        _is_substituted_amino_acid_product(participant)
        for participant in reaction.right_participants
        if not _is_activated_substitution_spectator_product(participant)
    )


def _has_pep_carboxyvinyl_transfer_context(reaction: Reaction) -> bool:
    """Return True for PEP-dependent carboxyvinyl/carboxyethyl transfer."""
    if not any(
        _is_phosphoenolpyruvate(participant)
        for participant in reaction.left_participants
    ):
        return False

    if not any(
        _is_phosphate_product(participant)
        for participant in reaction.right_participants
    ):
        return False

    if any(_is_pyruvate(participant) for participant in reaction.right_participants):
        return False

    acceptors = [
        participant
        for participant in reaction.left_participants
        if not _is_phosphoenolpyruvate(participant)
        and participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    products = [
        participant
        for participant in reaction.right_participants
        if not _is_phosphate_product(participant)
        and participant.chebi_id != CHEBI_H_PLUS
        and carbon_count(participant) > 0
    ]
    if not acceptors or not products:
        return False

    return any(
        carbon_count(product) >= carbon_count(acceptor) + 3
        for acceptor in acceptors
        for product in products
    )


def _has_polyamine_aminobutyl_transfer_context(reaction: Reaction) -> bool:
    """Return True for homospermidine/deoxyhypusine aminobutyl transfer."""
    left = reaction.left_participants
    right = reaction.right_participants
    has_homospermidine = _has_participant(right, CHEBI_HOMOSPERMIDINE, "homospermidine")
    has_deoxyhypusine = _has_participant(
        right, CHEBI_DEOXYHYPUSINE_PROTEIN, "deoxyhypusine"
    )
    has_spermidine = _has_participant(left, CHEBI_SPERMIDINE, "spermidine")
    putrescine_count = _participant_count(left, CHEBI_PUTRESCINE, "putrescine")
    has_diaminopropane = _has_participant(
        right,
        CHEBI_TRIMETHYLENEDIAMINE,
        "propane-1,3-diamine",
        "trimethylenediamine",
    )
    has_ammonium = _has_participant(right, CHEBI_NH4, "ammonium")

    if has_homospermidine and putrescine_count >= 2 and has_ammonium:
        return True
    if (
        has_homospermidine
        and has_spermidine
        and putrescine_count >= 1
        and has_diaminopropane
    ):
        return True
    return has_deoxyhypusine and has_spermidine and has_diaminopropane


def _has_organic_diphosphate_coupling_context(reaction: Reaction) -> bool:
    """Return True for non-hydrolytic coupling from an organic diphosphate donor."""
    if not any(
        _is_diphosphate_product(participant)
        for participant in reaction.right_participants
    ):
        return False

    donors = [
        participant
        for participant in reaction.left_participants
        if _is_organic_diphosphate_donor(participant)
    ]
    acceptors = [
        participant
        for participant in reaction.left_participants
        if not _is_organic_diphosphate_donor(participant)
        and participant.chebi_id != CHEBI_H_PLUS
        and carbon_count(participant) > 0
    ]
    products = [
        participant
        for participant in reaction.right_participants
        if not _is_diphosphate_product(participant)
        and participant.chebi_id != CHEBI_H_PLUS
        and carbon_count(participant) > 0
    ]
    if not donors or not acceptors or not products:
        return False

    return any(
        carbon_count(product) >= carbon_count(donor) + carbon_count(acceptor) - 1
        for donor in donors
        for acceptor in acceptors
        for product in products
    )


def _has_atp_methionine_adenosylation_context(reaction: Reaction) -> bool:
    """Return True for methionine/selenomethionine adenosyltransferase reactions."""
    return (
        any(_is_atp(participant) for participant in reaction.left_participants)
        and any(_is_water(participant) for participant in reaction.left_participants)
        and any(
            _is_methionine_adenosyl_acceptor(participant)
            for participant in reaction.left_participants
        )
        and any(
            _is_adenosylated_methionine_product(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_phosphate_product(participant)
            for participant in reaction.right_participants
        )
        and any(
            _is_diphosphate_product(participant)
            for participant in reaction.right_participants
        )
    )


def _has_small_carbonyl_phosphate_condensation_context(reaction: Reaction) -> bool:
    """Return True for C3/C4 carbonyl-phosphate donor condensations."""
    if not any(
        _is_phosphate_product(participant)
        for participant in reaction.right_participants
    ):
        return False

    left_core = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    donors = [
        participant
        for participant in left_core
        if _is_small_carbonyl_phosphate_donor(participant)
    ]
    acceptors = [
        participant
        for participant in left_core
        if not _is_small_carbonyl_phosphate_donor(participant)
    ]
    products = [
        participant
        for participant in reaction.right_participants
        if not _is_phosphate_product(participant)
        and participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        and carbon_count(participant) > 0
    ]
    if len(donors) != 1 or len(acceptors) != 1 or not products:
        return False

    donor = donors[0]
    acceptor = acceptors[0]
    return any(
        carbon_count(product) >= carbon_count(donor) + carbon_count(acceptor) - 1
        for product in products
    )


def _has_adenosyl_aminopropyl_donor(participants: list[Participant]) -> bool:
    return any(
        _is_adenosyl_aminopropyl_donor(participant) for participant in participants
    )


def _is_adenosyl_aminopropyl_donor(participant: Participant) -> bool:
    """Return True for SAM/decarboxylated SAM aminopropyl donors."""
    return participant.chebi_id in ADENOSYL_AMINOPROPYL_DONORS or _has_donor_text(
        _participant_text(participant)
    )


def _is_sam(participant: Participant) -> bool:
    """Return True for S-adenosyl-L-methionine donors."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_SAM or "s-adenosyl-l-methionine" in text


def _has_methylthioadenosine(participants: list[Participant]) -> bool:
    return any(_is_methylthioadenosine(participant) for participant in participants)


def _is_methylthioadenosine(participant: Participant) -> bool:
    """Return True for methylthioadenosine leaving-group products."""
    return participant.chebi_id == CHEBI_METHYLTHIOADENOSINE or (
        _has_methylthioadenosine_text(_participant_text(participant))
    )


def _is_fluoride(participant: Participant) -> bool:
    """Return True for fluoride acceptors."""
    name = (participant.name or "").lower().strip()
    return participant.chebi_id == CHEBI_FLUORIDE or name == "fluoride"


def _is_fluoroadenosine(participant: Participant) -> bool:
    """Return True for 5'-deoxy-5'-fluoroadenosine products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_FLUOROADENOSINE or (
        "fluoro" in text and "adenosine" in text
    )


def _is_methionine(participant: Participant) -> bool:
    """Return True for methionine products, excluding adenosylated methionine."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_METHIONINE or (
        "methionine" in text and "adenosyl" not in text
    )


def _is_dimethyl_ribityl_lumazine(participant: Participant) -> bool:
    """Return True for the riboflavin synthase lumazine substrate."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_DIMETHYL_RIBITYL_LUMAZINE or (
        "dimethyl" in text and "ribityl" in text and "lumazine" in text
    )


def _is_ribitylamino_uracil(participant: Participant) -> bool:
    """Return True for the riboflavin synthase uracil coproduct."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_RIBITYLAMINO_URACIL or (
        "ribitylamino" in text and "uracil" in text
    )


def _is_riboflavin(participant: Participant) -> bool:
    """Return True for riboflavin products."""
    return (
        participant.chebi_id == CHEBI_RIBOFLAVIN
        or "riboflavin" in _participant_text(participant)
    )


def _is_porphobilinogen(participant: Participant) -> bool:
    """Return True for porphobilinogen substrates."""
    return (
        participant.chebi_id == CHEBI_PORPHOBILINOGEN
        or "porphobilinogen" in _participant_text(participant)
    )


def _is_hydroxymethylbilane(participant: Participant) -> bool:
    """Return True for hydroxymethylbilane tetrapyrrole products."""
    return (
        participant.chebi_id == CHEBI_HYDROXYMETHYLBILANE
        or "hydroxymethylbilane" in _participant_text(participant)
    )


def _is_ammonium(participant: Participant) -> bool:
    """Return True for ammonium products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_NH4 or "ammonium" in text or "nh4" in text


def _is_carboxyvinyl_oxybenzoate(participant: Participant) -> bool:
    """Return True for the aminodeoxyfutalosine aryl acceptor."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_CARBOXYVINYL_OXYBENZOATE or (
        "carboxyvinyl" in text and "oxy" in text and "benzoate" in text
    )


def _is_aminodeoxyfutalosine(participant: Participant) -> bool:
    """Return True for aminodeoxyfutalosine products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_AMINODEOXYFUTALOSINE or (
        "aminodeoxyfutalos" in text or "amino-6-deoxyfutalosine" in text
    )


def _is_hydrogencarbonate(participant: Participant) -> bool:
    """Return True for hydrogencarbonate products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_HYDROGENCARBONATE or (
        "hydrogencarbonate" in text or "bicarbonate" in text
    )


def _is_long_chain_fatty_alcohol(participant: Participant) -> bool:
    """Return True for long-chain fatty alcohol donors."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_LONG_CHAIN_FATTY_ALCOHOL or (
        "fatty alcohol" in text
    )


def _is_acylglycerone_phosphate(participant: Participant) -> bool:
    """Return True for acylglycerone phosphate acceptors."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_ACYLGLYCERONE_PHOSPHATE or (
        "acylglycerone" in text and "phosphate" in text
    )


def _is_alkylglycerone_phosphate(participant: Participant) -> bool:
    """Return True for alkylglycerone phosphate products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_ALKYLGLYCERONE_PHOSPHATE or (
        "alkylglycerone" in text and "phosphate" in text
    )


def _is_long_chain_fatty_acid(participant: Participant) -> bool:
    """Return True for long-chain fatty acid products."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_LONG_CHAIN_FATTY_ACID or ("fatty acid" in text)


def _has_aminopropyl_product_context(participants: list[Participant]) -> bool:
    return _has_aminopropyl_text(
        " ".join(_participant_text(participant) for participant in participants)
    )


def _has_donor_text(text: str) -> bool:
    return any(marker in text for marker in DONOR_NAME_MARKERS)


def _has_methylthioadenosine_text(text: str) -> bool:
    return any(marker in text for marker in METHYLTHIOADENOSINE_MARKERS)


def _has_aminopropyl_text(text: str) -> bool:
    return any(marker in text for marker in AMINOPROPYL_PRODUCT_MARKERS)


def _is_activated_amino_acid_donor(participant: Participant) -> bool:
    """Return True for O-acyl or O-phospho serine/homoserine donors."""
    text = _participant_text(participant)
    return participant.chebi_id in ACTIVATED_AMINO_ACID_DONORS or any(
        marker in text for marker in ACTIVATED_AMINO_ACID_DONOR_MARKERS
    )


def _is_activated_amino_acid_leaving_group(participant: Participant) -> bool:
    """Return True for small groups released by activated amino-acid donors."""
    name = (participant.name or "").lower().strip()
    return participant.chebi_id in ACTIVATED_AMINO_ACID_LEAVING_GROUPS or name in (
        "acetate",
        "phosphate",
        "polyphosphate",
        "succinate",
    )


def _is_external_substitution_acceptor(participant: Participant) -> bool:
    """Return True for a real acceptor, excluding donor, water, and hydron."""
    return participant.chebi_id not in {
        CHEBI_H2O,
        CHEBI_H_PLUS,
    } and not _is_activated_amino_acid_donor(participant)


def _is_activated_substitution_spectator_product(participant: Participant) -> bool:
    """Return True for byproducts that should not count as substituted products."""
    return (
        participant.chebi_id == CHEBI_H_PLUS
        or _is_activated_amino_acid_leaving_group(participant)
    )


def _is_substituted_amino_acid_product(participant: Participant) -> bool:
    """Return True for amino-acid or tRNA aminoacyl products."""
    return is_amino_acid_like(participant) or is_trna_like(participant)


def _is_phosphoenolpyruvate(participant: Participant) -> bool:
    """Return True for phosphoenolpyruvate donor participants."""
    text = _participant_text(participant)
    return participant.chebi_id == CHEBI_PHOSPHOENOLPYRUVATE or any(
        marker in text for marker in ("phosphoenolpyruvate", "phosphonatoenolpyruvate")
    )


def _is_atp(participant: Participant) -> bool:
    """Return True for ATP participants."""
    return participant.chebi_id == CHEBI_ATP or (
        participant.name or ""
    ).lower().strip() in {"atp", "atp(4-)"}


def _is_water(participant: Participant) -> bool:
    """Return True for water participants."""
    return (
        participant.chebi_id == CHEBI_H2O
        or (participant.name or "").lower().strip() == "water"
    )


def _is_phosphate_product(participant: Participant) -> bool:
    """Return True for orthophosphate products, excluding diphosphate."""
    name = (participant.name or "").lower().strip()
    return participant.chebi_id in {
        CHEBI_PHOSPHATE,
        CHEBI_ALT_PHOSPHATE,
        CHEBI_PHOSPHATE_3_MINUS,
    } or name in {"phosphate", "polyphosphate"}


def _is_pyruvate(participant: Participant) -> bool:
    """Return True for pyruvate products."""
    return (
        participant.chebi_id == CHEBI_PYRUVATE
        or (participant.name or "").lower().strip() == "pyruvate"
    )


def _is_organic_diphosphate_donor(participant: Participant) -> bool:
    """Return True for carbon-bearing donors with exactly two phosphate groups."""
    return carbon_count(participant) > 0 and phosphate_count(participant) == 2


def _is_diphosphate_product(participant: Participant) -> bool:
    """Return True for diphosphate products."""
    name = (participant.name or "").lower().strip()
    return participant.chebi_id == CHEBI_DIPHOSPHATE or name in {
        "diphosphate",
        "diphosphate(3-)",
    }


def _is_methionine_adenosyl_acceptor(participant: Participant) -> bool:
    """Return True for methionine or selenomethionine adenosyl acceptors."""
    text = _participant_text(participant)
    return participant.chebi_id in {
        CHEBI_METHIONINE,
        CHEBI_SELENOMETHIONINE,
    } or (
        "methionine" in text
        and "adenosyl" not in text
        and carbon_count(participant) > 0
    )


def _is_adenosylated_methionine_product(participant: Participant) -> bool:
    """Return True for S/Se-adenosylated methionine products."""
    text = _participant_text(participant)
    return participant.chebi_id in {
        CHEBI_SAM,
        CHEBI_ADENOSYLSELENOMETHIONINE,
    } or ("adenosyl" in text and "methionine" in text and carbon_count(participant) > 0)


def _is_small_carbonyl_phosphate_donor(participant: Participant) -> bool:
    """Return True for small non-nitrogenous carbonyl phosphate donors."""
    return (
        not _is_phosphoenolpyruvate(participant)
        and phosphate_count(participant) == 1
        and 3 <= carbon_count(participant) <= 4
        and nitrogen_count(participant) == 0
        and _carbonyl_count(participant) >= 1
    )


def _carbonyl_count(participant: Participant) -> int:
    """Count carbonyl groups in a participant."""
    return count_pattern(participant, _CARBONYL_SMARTS)


def _has_participant(
    participants: list[Participant], chebi_id: str, *text_markers: str
) -> bool:
    """Return True when any participant matches an identifier or text marker."""
    return any(
        participant.chebi_id == chebi_id
        or any(marker in _participant_text(participant) for marker in text_markers)
        for participant in participants
    )


def _participant_count(
    participants: list[Participant], chebi_id: str, *text_markers: str
) -> int:
    """Count participants matching an identifier or text marker."""
    return sum(
        1
        for participant in participants
        if participant.chebi_id == chebi_id
        or any(marker in _participant_text(participant) for marker in text_markers)
    )


def _participant_stoich_count(
    participants: list[Participant], predicate: Callable[[Participant], bool]
) -> int:
    """Count participants, honoring fixed stoichiometric coefficients."""
    return sum(
        max(participant.count, 1)
        for participant in participants
        if predicate(participant)
    )


def _participant_text(participant: Participant) -> str:
    return f"{participant.name or ''} {participant.chebi_id or ''}".lower()
