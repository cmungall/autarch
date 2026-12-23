"""ABC-type transporter activity."""

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_ADP, CHEBI_ATP, CHEBI_H2O, CHEBI_PHOSPHATE
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.abc_type_carbohydrate_transporter import ABCTypeCarbohydrateTransporter
from autarch.ontology.abc_type_polar_amino_acid_transporter import ABCTypePolarAminoAcidTransporter
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE
from autarch.ontology.transport_utils import CHEBI_POLYPHOSPHATE, transported_pairs


class ABCTypeTransporterActivity(ExplicitGoAggregate):
    """ABC-type transporter activity."""

    GO_ID = "GO:0140359"
    CONCEPT_PHRASE = "ABC-type transporter activity"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (ABCTypeCarbohydrateTransporter, ABCTypePolarAminoAcidTransporter,)
    SUPPORTED_TRANSPORT_CONTEXTS: ClassVar[dict[tuple[str, str, str], str]] = {
        ("CHEBI:16189", "out", "in"): "sulfate import",
        ("CHEBI:35267", "out", "in"): "quaternary ammonium import",
        ("CHEBI:29034", "out", "in"): "ferric iron import",
        ("CHEBI:17632", "out", "in"): "nitrate import",
        ("CHEBI:83228", "in", "out"): "oligopeptide export",
        ("CHEBI:507393", "out", "in"): "taurine import",
        ("CHEBI:29101", "in", "out"): "sodium export",
        ("CHEBI:58342", "out", "in"): "acyl-CoA import",
        ("CHEBI:49786", "out", "in"): "nickel import",
        ("CHEBI:29035", "out", "in"): "manganese import",
        ("CHEBI:140785", "out", "in"): "cobalamin import",
        ("CHEBI:16215", "out", "in"): "phosphonate import",
        ("CHEBI:90779", "in", "out"): "S-substituted glutathione export",
        ("CHEBI:60344", "in", "out"): "heme export",
        ("CHEBI:16235", "out", "in"): "guanine import",
        ("CHEBI:57597", "out", "in"): "glycerol-3-phosphate import",
        ("CHEBI:36264", "out", "in"): "molybdate import",
        ("CHEBI:29985", "out", "in"): "glutamate import",
        ("CHEBI:57932", "out", "in"): "D-methionine import",
        ("CHEBI:35235", "in", "out"): "cysteine export",
        ("CHEBI:29105", "out", "in"): "zinc import",
        ("CHEBI:40822", "out", "in"): "allose import",
        ("CHEBI:18385", "out", "in"): "thiamine import",
        ("CHEBI:33542", "out", "in"): "thiosulfate import",
        ("CHEBI:58359", "out", "in"): "glutamine import",
        ("CHEBI:326268", "out", "in"): "putrescine import",
        ("CHEBI:57834", "out", "in"): "spermidine import",
        ("CHEBI:17750", "out", "in"): "glycine betaine import",
        ("CHEBI:64677", "in", "out"): "daunorubicin export",
        ("CHEBI:6076", "in", "out"): "itraconazole export",
        ("CHEBI:46502", "in", "out"): "tungstate export",
    }

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(reaction) or _has_identifier_evidence(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported ABC-type ATP-hydrolysis transport contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="No molecule transported between locations",
            )

        if not _has_atp_hydrolysis(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="No ATP hydrolysis coupling for ABC-type transport",
            )

        matched_contexts = []
        for left_participant, right_participant in transported_pairs(reaction):
            if left_participant.chebi_id in {
                CHEBI_ATP,
                CHEBI_ADP,
                CHEBI_H2O,
                CHEBI_PHOSPHATE,
                CHEBI_POLYPHOSPHATE,
            }:
                continue
            key = (
                left_participant.chebi_id or "",
                left_participant.location or "",
                right_participant.location or "",
            )
            context = self.SUPPORTED_TRANSPORT_CONTEXTS.get(key)
            if context is None:
                return ClassificationResult(
                    is_member=False,
                    explanation="Transported substrate/direction is not a supported ABC-type context",
                )
            matched_contexts.append(context)

        if not matched_contexts:
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate beyond ATP-hydrolysis participants",
            )

        return ClassificationResult(
            is_member=True,
            explanation=f"ABC-type ATP-hydrolysis transport: {', '.join(matched_contexts)}",
        )


def _has_atp_hydrolysis(reaction: Reaction) -> bool:
    """Return True when ATP and water are consumed with ADP and phosphate produced."""
    left_ids = {participant.chebi_id for participant in reaction.left_participants}
    right_ids = {participant.chebi_id for participant in reaction.right_participants}
    return (
        CHEBI_ATP in left_ids
        and CHEBI_H2O in left_ids
        and CHEBI_ADP in right_ids
        and bool({CHEBI_PHOSPHATE, CHEBI_POLYPHOSPHATE} & right_ids)
    )


def _has_identifier_evidence(reaction: Reaction) -> bool:
    """Return True when participant IDs or names are available for context checks."""
    return all(
        participant.chebi_id is not None
        or participant.name is not None
        or participant.polymer_index is not None
        for participant in reaction.all_participants()
    )
