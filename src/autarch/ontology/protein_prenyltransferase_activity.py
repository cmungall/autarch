"""protein prenyltransferase activity."""

from __future__ import annotations

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_DIPHOSPHATE
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.prenyltransferase import PRENYL_DIPHOSPHATES
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_CYSTEINYL_PROTEIN = "CHEBI:29950"
PRENYLATED_CYSTEINYL_PROTEINS = {
    "CHEBI:86019",
    "CHEBI:86021",
}
_PRENYLATED_THIOETHER = Chem.MolFromSmarts("[SX2]-[CH2]-[CH]=[C]")


class ProteinPrenyltransferaseActivity(ReactionClass):
    """protein prenyltransferase activity.

    Catalysis of transfer of a farnesyl or geranylgeranyl group from a prenyl
    diphosphate donor to a cysteine residue in a protein.
    """

    GO_ID = "GO:0008318"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "Protein prenyltransferase activity: prenyl diphosphate donor forms an S-prenyl cysteinyl-protein",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "Protein prenyltransferase activity: prenyl diphosphate donor forms an S-prenyl cysteinyl-protein (reverse reaction orientation)",
        )
        if reverse.is_member:
            return reverse

        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
        explanation: str,
    ) -> ClassificationResult:
        if not any(_is_prenyl_diphosphate(participant) for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a prenyl diphosphate donor",
            )
        if not any(participant.chebi_id == CHEBI_DIPHOSPHATE for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires diphosphate release",
            )
        if not any(_is_cysteinyl_protein_acceptor(participant) for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a cysteinyl-protein acceptor",
            )
        if not any(_is_prenylated_cysteinyl_protein(participant) for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires an S-prenyl cysteinyl-protein product",
            )

        return ClassificationResult(is_member=True, explanation=explanation)


def _is_prenyl_diphosphate(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in PRENYL_DIPHOSPHATES or (
        "diphosphate" in name
        and any(
            marker in name
            for marker in (
                "farnesyl",
                "geranylgeranyl",
                "nerylneryl",
            )
        )
    )


def _is_cysteinyl_protein_acceptor(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return (
        participant.chebi_id == CHEBI_CYSTEINYL_PROTEIN
        or (is_protein_like(participant) and "cystein" in name)
    )


def _is_prenylated_cysteinyl_protein(participant: Participant) -> bool:
    if participant.chebi_id in PRENYLATED_CYSTEINYL_PROTEINS:
        return True

    name = (participant.name or "").lower()
    if not is_protein_like(participant) or "cystein" not in name:
        return False
    if any(marker in name for marker in ("farnesyl", "geranylgeranyl", "prenyl")):
        return True

    mol = participant.get_mol()
    return (
        mol is not None
        and _PRENYLATED_THIOETHER is not None
        and mol.HasSubstructMatch(_PRENYLATED_THIOETHER)
    )
