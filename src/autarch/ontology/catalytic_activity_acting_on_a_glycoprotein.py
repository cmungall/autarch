"""catalytic activity, acting on a glycoprotein."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.glycosyltransferase import Glycosyltransferase
from autarch.ontology.reaction import IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_H2O = "CHEBI:15377"
CHEBI_SERINE_PROTEIN = "CHEBI:29999"
CHEBI_THREONINE_PROTEIN = "CHEBI:30013"

CHEBI_O_GLCNAC_SERINE_PROTEIN = "CHEBI:90838"
CHEBI_O_GLCNAC_THREONINE_PROTEIN = "CHEBI:90840"
CHEBI_N_ACETYL_GLCOSAMINE = "CHEBI:506227"

CHEBI_CORE1_SERINE_PROTEIN = "CHEBI:137949"
CHEBI_CORE1_THREONINE_PROTEIN = "CHEBI:137950"
CHEBI_CORE1_DISACCHARIDE = "CHEBI:546807"

GLYCOPROTEIN_HYDROLASE_PAIRS = (
    (
        {CHEBI_O_GLCNAC_SERINE_PROTEIN, CHEBI_H2O},
        {CHEBI_SERINE_PROTEIN, CHEBI_N_ACETYL_GLCOSAMINE},
    ),
    (
        {CHEBI_O_GLCNAC_THREONINE_PROTEIN, CHEBI_H2O},
        {CHEBI_THREONINE_PROTEIN, CHEBI_N_ACETYL_GLCOSAMINE},
    ),
    (
        {CHEBI_CORE1_SERINE_PROTEIN, CHEBI_H2O},
        {CHEBI_SERINE_PROTEIN, CHEBI_CORE1_DISACCHARIDE},
    ),
    (
        {CHEBI_CORE1_THREONINE_PROTEIN, CHEBI_H2O},
        {CHEBI_THREONINE_PROTEIN, CHEBI_CORE1_DISACCHARIDE},
    ),
)


class CatalyticActivityActingOnAGlycoprotein(ReactionClass):
    """catalytic activity, acting on a glycoprotein."""

    GO_ID = "GO:0140103"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if _matches_glycoprotein_hydrolase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Catalytic activity acting on a glycoprotein: exact "
                    "glycoprotein O-glycan hydrolysis"
                ),
            )

        left_proteins = [
            participant
            for participant in reaction.left_participants
            if is_protein_like(participant)
        ]
        right_proteins = [
            participant
            for participant in reaction.right_participants
            if is_protein_like(participant)
        ]
        if not left_proteins or not right_proteins:
            return ClassificationResult(
                is_member=False,
                explanation="Requires protein-like participants on both sides of the reaction",
            )

        glyco = Glycosyltransferase().check_direct_transfer(reaction)
        if not glyco.is_member:
            return ClassificationResult(
                is_member=False,
                explanation="No glycoprotein-directed glycosyl transfer pattern detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation=(
                "Catalytic activity acting on a glycoprotein: glycosyl transfer "
                "on a protein-like substrate"
            ),
        )


def _matches_glycoprotein_hydrolase(reaction: Reaction) -> bool:
    return any(
        (
            _has_required(reaction.left_participants, left_required)
            and _has_required(reaction.right_participants, right_required)
        )
        or (
            _has_required(reaction.right_participants, left_required)
            and _has_required(reaction.left_participants, right_required)
        )
        for left_required, right_required in GLYCOPROTEIN_HYDROLASE_PAIRS
    )


def _has_required(participants: list[Participant], required: set[str]) -> bool:
    chebi_ids = {participant.chebi_id for participant in participants}
    return required <= chebi_ids
