"""Ligase reaction classification for carbon-nitrogen bond formation.

EC 6.3: Ligases forming carbon-nitrogen bonds.

The parent class is an explicit union of the supported EC 6.3 child rules. The
older broad ATP-fusion heuristic was prone to calling unrelated ATP-dependent
chemistry C-N ligation; the child rules keep the parent grounded in the
specific acid-ammonia, acid-amino-acid, glutamine-amido donor, and biotin
protein-ligation contexts currently modeled.
"""

from __future__ import annotations

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CMP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GMP,
    CHEBI_GTP,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UMP,
    CHEBI_UTP,
)
from autarch.ontology.acid_amino_acid_ligase import AcidAminoAcidLigase
from autarch.ontology.acid_ammonia_or_amide_ligase import AcidAmmoniaOrAmideLigase
from autarch.ontology.biotin_biotin_carboxyl_carrier_protein_ligase import (
    BiotinBiotinCarboxylCarrierProteinLigase,
)
from autarch.ontology.carbon_nitrogen_ligase_with_glutamine_as_amido_n_donor import (
    CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor,
)
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.ligase import Ligase
from autarch.ontology.reaction import ReactionClass

CHEBI_POLYPHOSPHATE = "CHEBI:16838"


class LigaseFormingCarbonNitrogenBonds(Ligase):
    """ligase forming carbon-nitrogen bonds."""

    GO_ID = "GO:0016879"
    EC_NUMBER_PREFIX = "6.3.-.-"
    CHILD_CLASSES: ClassVar[tuple[type[ReactionClass], ...]] = (
        AcidAmmoniaOrAmideLigase,
        AcidAminoAcidLigase,
        BiotinBiotinCarboxylCarrierProteinLigase,
        CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor,
    )
    NTP_REACTANTS: ClassVar[set[str]] = {CHEBI_ATP, CHEBI_GTP, CHEBI_UTP, CHEBI_CTP}
    SPENT_NUCLEOTIDES: ClassVar[set[str]] = {
        CHEBI_ADP,
        CHEBI_AMP,
        CHEBI_GDP,
        CHEBI_GMP,
        CHEBI_UDP,
        CHEBI_UMP,
        CHEBI_CDP,
        CHEBI_CMP,
    }
    PHOSPHATE_PRODUCTS: ClassVar[set[str]] = {
        CHEBI_PHOSPHATE,
        CHEBI_DIPHOSPHATE,
        CHEBI_POLYPHOSPHATE,
    }
    SUPPORTED_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("5-formyl", "tetrahydrofolate"),
            ("methenyltetrahydrofolate",),
            "5-formyltetrahydrofolate cyclo-ligase",
        ),
        (
            ("tetrahydrofolate", "formate"),
            ("10-formyltetrahydrofolate",),
            "formate-tetrahydrofolate ligase",
        ),
        (
            ("dihydrofolate", "formate"),
            ("10-formyldihydrofolate",),
            "formate-dihydrofolate ligase",
        ),
        (
            ("citrulline", "aspartate"),
            ("arginino)succinate",),
            "argininosuccinate synthetase",
        ),
        (
            ("imp", "aspartate"),
            ("dicarboxyethyl", "amp"),
            "adenylosuccinate synthetase",
        ),
        (
            ("biotinyl", "lysyl", "hydrogencarbonate"),
            ("carboxybiotinyl", "lysyl"),
            "biotin carboxylase carrier-protein carboxylation",
        ),
        (
            ("ribose 5-phosphate", "nh4"),
            ("ribosylamine",),
            "phosphoribosylamine synthetase",
        ),
        (
            ("hydrogencarbonate", "nh4"),
            ("carbamoyl phosphate",),
            "carbamoyl-phosphate synthetase",
        ),
        (
            ("xmp", "nh4"),
            ("gmp",),
            "GMP synthetase ammonia branch",
        ),
        (
            ("ribosyl)imidazole", "hydrogencarbonate"),
            ("carboxyamino",),
            "phosphoribosylimidazole carboxylase",
        ),
        (
            ("urea", "hydrogencarbonate"),
            ("urea-1-carboxylate",),
            "urea carboxylase",
        ),
        (
            ("diammoniononanoate", "co2"),
            ("dethiobiotin",),
            "dethiobiotin synthetase",
        ),
        (
            ("imidazole-4-acetate", "ribose 1-diphosphate"),
            ("phosphoribosyl)imidazole-4-acetate",),
            "ATP-coupled phosphoribosylimidazole acetate ligation",
        ),
        (
            ("formamido", "ribosyl)acetamidine"),
            ("ribosyl)imidazole",),
            "aminoimidazole ribonucleotide synthetase",
        ),
        (
            ("carboxyethyl", "arginine"),
            ("deoxyamidinoproclavaminate",),
            "deoxyamidinoproclavaminate synthetase",
        ),
        (
            ("glutathionylspermidine", "glutathione"),
            ("trypanothione",),
            "trypanothione synthetase",
        ),
        (
            ("utp", "glutamine"),
            ("ctp", "glutamate"),
            "CTP synthase glutamine branch",
        ),
        (
            ("udp-n-acetyl", "diaminopimelate"),
            ("muramoyl", "diaminopimelate"),
            "UDP-MurNAc peptide ligase",
        ),
        (
            ("nicotinate", "ribose 1-diphosphate"),
            ("nicotinate beta-d-ribonucleotide",),
            "ATP-coupled nicotinate phosphoribosyl ligation",
        ),
        (
            ("cytidine", "trna", "lysine"),
            ("lysidine", "trna"),
            "tRNA lysidine synthetase",
        ),
        (
            ("glcnac", "mur2ac", "d-aspartate"),
            ("d-asp", "l-lys"),
            "peptidoglycan D-aspartate ligase",
        ),
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        """Return True if any supported EC 6.3 child can evaluate the reaction."""
        return aggregate_explicit_child_supports_evaluation(
            reaction,
            cls.CHILD_CLASSES,
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for C-N ligase chemistry via curated EC 6.3 children."""
        child_result = aggregate_explicit_child_membership(
            reaction,
            type(self).CHILD_CLASSES,
            "Ligase forming carbon-nitrogen bonds",
        )
        if child_result.is_member:
            return child_result

        supported_context = self._supported_named_context(reaction)
        if supported_context is not None:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Ligase forming carbon-nitrogen bonds: "
                    f"{supported_context}"
                ),
            )

        return child_result

    @classmethod
    def _supported_named_context(cls, reaction: Reaction) -> str | None:
        """Return a supported named EC 6.3 context outside the child rules."""
        if reaction.is_transport_reaction():
            return None

        left_text, right_text = _side_text(reaction)
        if not cls._has_triphosphate_coupling(reaction, left_text, right_text):
            return None

        for left_markers, right_markers, explanation in cls.SUPPORTED_CONTEXTS:
            if all(marker in left_text for marker in left_markers) and all(
                marker in right_text for marker in right_markers
            ):
                return explanation
        return None

    @classmethod
    def _has_triphosphate_coupling(
        cls,
        reaction: Reaction,
        left_text: str,
        right_text: str,
    ) -> bool:
        """Check for NTP consumption with phosphate or diphosphate release."""
        has_ntp = any(
            participant.chebi_id in cls.NTP_REACTANTS
            for participant in reaction.left_participants
        ) or any(token in left_text for token in ("atp", "gtp", "utp", "ctp"))
        has_spent_nucleotide = any(
            participant.chebi_id in cls.SPENT_NUCLEOTIDES
            for participant in reaction.right_participants
        ) or any(
            token in right_text
            for token in ("adp", "amp", "gdp", "gmp", "udp", "ump", "cdp", "cmp")
        )
        has_phosphate_product = any(
            participant.chebi_id in cls.PHOSPHATE_PRODUCTS
            for participant in reaction.right_participants
        ) or _has_free_phosphate_product(reaction)
        return has_ntp and has_spent_nucleotide and has_phosphate_product


def _side_text(reaction: Reaction) -> tuple[str, str]:
    """Return normalized left/right text from the RHEA label and names."""
    label_lower = reaction.label.lower() if reaction.label else ""
    label_parts = label_lower.split("=")
    left_parts = [label_parts[0]] if label_parts else []
    right_parts = [label_parts[1]] if len(label_parts) > 1 else []
    left_parts.extend(_participant_text(participant) for participant in reaction.left_participants)
    right_parts.extend(_participant_text(participant) for participant in reaction.right_participants)
    return _normalize_text(" ".join(left_parts)), _normalize_text(" ".join(right_parts))


def _participant_text(participant: Participant) -> str:
    name = participant.name or ""
    chebi_id = participant.chebi_id or ""
    return f"{name} {chebi_id}"


def _normalize_text(text: str) -> str:
    return text.lower()


def _has_free_phosphate_product(reaction: Reaction) -> bool:
    """Return True for a standalone phosphate coproduct by name or label token."""
    phosphate_names = {"phosphate", "diphosphate", "polyphosphate"}
    if any(
        (participant.name or "").lower() in phosphate_names
        for participant in reaction.right_participants
    ):
        return True

    label_lower = reaction.label.lower() if reaction.label else ""
    label_parts = label_lower.split("=")
    if len(label_parts) < 2:
        return False

    for token in label_parts[1].split("+"):
        normalized = token.strip()
        while normalized and normalized[0].isdigit():
            normalized = normalized[1:].strip()
        if normalized.startswith("n "):
            normalized = normalized[2:].strip()
        if normalized in phosphate_names:
            return True
    return False
