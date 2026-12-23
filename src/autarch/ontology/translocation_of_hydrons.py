"""translocation of hydrons."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.cytochrome_c_oxidase import CytochromeCOxidase
from autarch.ontology.transport_utils import CHEBI_POLYPHOSPHATE, has_hydron_translocation


class TranslocationOfHydrons(ExplicitEcAggregate):
    """translocation of hydrons."""

    EC_NUMBER_PREFIX = '7.1.-.-'
    CHILD_CLASSES = (
        CytochromeCOxidase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return all(
            participant.chebi_id is not None or participant.name is not None
            for participant in reaction.all_participants()
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if has_hydron_translocation(reaction) and _has_primary_energy_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Energy-coupled hydron translocation between membrane locations",
            )
        if _has_quinol_cytochrome_c_reductase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Quinol-cytochrome c reductase proton translocation context",
            )
        return super().check_membership_impl(reaction)


def _has_primary_energy_context(reaction: Reaction) -> bool:
    """Return True for ATP/GTP, diphosphate, or respiratory redox coupling."""
    left_ids = {participant.chebi_id for participant in reaction.left_participants}
    right_ids = {participant.chebi_id for participant in reaction.right_participants}
    label = reaction.label.casefold()
    return (
        (CHEBI_ATP in left_ids and CHEBI_ADP in right_ids)
        or (CHEBI_GTP in left_ids and CHEBI_GDP in right_ids)
        or (
            CHEBI_DIPHOSPHATE in left_ids
            and CHEBI_H2O in left_ids
            and (CHEBI_PHOSPHATE in right_ids or CHEBI_POLYPHOSPHATE in right_ids)
        )
        or (
            CHEBI_O2 in left_ids
            and CHEBI_H2O in right_ids
            and ("quinol" in label or "cytochrome" in label)
        )
    )


def _has_quinol_cytochrome_c_reductase_context(reaction: Reaction) -> bool:
    """Return True for EC 7.1.1.8 labels that export protons without H+(in)."""
    label = reaction.label.casefold()
    if not label:
        return False
    return (
        "quinol" in label
        and "quinone" in label
        and ("cytochrome c" in label or "cytochrome-c" in label)
        and "h(+)(out)" in label
    )
