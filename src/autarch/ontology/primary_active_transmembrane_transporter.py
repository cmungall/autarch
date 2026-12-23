"""Translocase reaction classification.

Translocases catalyze active transport of ions or molecules across membranes.
EC 7.x.x.x in the enzyme classification system (added in 2018).

GO Hierarchy:
- GO:0015399 primary active transmembrane transporter activity (= EC:7.-.-.-)
  - GO:0042626 ATPase-coupled transmembrane transporter activity (more specific)

Detection is based on:
- Location annotations showing same molecule on both sides (in/out)
- Primary energy source coupling (ATP, redox, or photon energy)
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.transport_utils import (
    CHEBI_POLYPHOSPHATE,
    has_hydron_translocation,
)
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NAD_PLUS,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)


class PrimaryActiveTransmembraneTransporter(ReactionClass):
    """primary active transmembrane transporter

    Enables the transfer of a solute from one side of a membrane to the other,
    up the solute's concentration gradient. Transport is powered by a primary
    energy source (chemical such as ATP hydrolysis, redox energy, or photon energy).

    This is the generic EC 7.x.x.x translocase class.

    Common examples:
    - Ion pumps driven by ATP, redox, or light
    - ABC transporters
    - P-type ATPases

    Note: EC 7.x.x.x is a newer classification (2018) for translocases.
    Many are still classified under EC 3.6.3.x (ATP-driven transport).
    """

    GO_ID: ClassVar[Optional[str]] = "GO:0015399"  # primary active transmembrane transporter activity
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "7.-.-.-"  # Translocases
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a primary active translocase.

        Strategy:
        1. Must be a transport reaction (same molecule, different locations)
        2. Must have primary energy coupling (ATP, redox, or similar)
        """
        has_transport = reaction.is_transport_reaction()
        has_named_electron_transfer = _has_quinol_cytochrome_c_reductase_context(
            reaction
        ) or _has_transmembrane_ascorbate_ferrireductase_context(reaction)

        # Must be a transport reaction (same molecule, different locations), or
        # a strict named transmembrane electron-transfer context where the cache
        # represents electron movement without the same molecule on both sides.
        if not (has_transport or has_named_electron_transfer):
            return ClassificationResult(
                is_member=False,
                explanation="No molecule transported between locations"
            )

        # Get transported molecules
        transported = reaction.get_transported_molecules()
        if not transported and not has_named_electron_transfer:
            return ClassificationResult(
                is_member=False,
                explanation="No transported molecules detected"
            )

        # Must have primary energy coupling
        energy_type = _primary_energy_type(reaction)
        if energy_type is None:
            return ClassificationResult(
                is_member=False,
                explanation="No primary energy coupling - passive transport, not translocase"
            )

        # Build explanation with transport details
        transport_info = []
        for mol_id, from_loc, to_loc in transported:
            transport_info.append(f"{mol_id}: {from_loc}→{to_loc}")
        if not transport_info:
            transport_info.append("transmembrane electron-transfer context")

        return ClassificationResult(
            is_member=True,
            explanation=f"Primary active translocase ({energy_type}-coupled): {', '.join(transport_info)}"
        )


PHOSPHATE_PRODUCT_IDS = {CHEBI_PHOSPHATE, CHEBI_POLYPHOSPHATE, "CHEBI:16838"}


def _primary_energy_type(reaction: Reaction) -> str | None:
    """Return the recognized primary energy source for a transport reaction."""
    left_ids = {participant.chebi_id for participant in reaction.left_participants}
    right_ids = {participant.chebi_id for participant in reaction.right_participants}
    label = (reaction.label or "").casefold()

    if (
        CHEBI_ATP in left_ids
        and CHEBI_ADP in right_ids
        and CHEBI_H2O in left_ids
        and right_ids & PHOSPHATE_PRODUCT_IDS
    ):
        return "ATP hydrolysis"
    if (
        CHEBI_GTP in left_ids
        and CHEBI_GDP in right_ids
        and CHEBI_H2O in left_ids
        and right_ids & PHOSPHATE_PRODUCT_IDS
    ):
        return "GTP hydrolysis"
    if CHEBI_NADH in left_ids and CHEBI_NAD_PLUS in right_ids:
        return "redox"
    if CHEBI_NADPH in left_ids and CHEBI_NADP_PLUS in right_ids:
        return "redox"
    if (
        has_hydron_translocation(reaction)
        and CHEBI_DIPHOSPHATE in left_ids
        and CHEBI_H2O in left_ids
        and right_ids & PHOSPHATE_PRODUCT_IDS
    ):
        return "diphosphate hydrolysis"
    if reaction.is_transport_reaction() and CHEBI_CO2 in right_ids:
        return "decarboxylation"
    if (
        has_hydron_translocation(reaction)
        and CHEBI_O2 in left_ids
        and CHEBI_H2O in right_ids
        and ("quinol" in label or "ubiquinol" in label or "cytochrome" in label)
    ):
        return "respiratory redox"
    if _has_quinol_cytochrome_c_reductase_context(reaction):
        return "respiratory redox"
    if _has_transmembrane_ascorbate_ferrireductase_context(reaction):
        return "transmembrane redox"
    return None


def _has_quinol_cytochrome_c_reductase_context(reaction: Reaction) -> bool:
    """Return True for EC 7.1.1.8 labels that export protons without H+(in)."""
    label = (reaction.label or "").casefold()
    if not label:
        return False
    return (
        "quinol" in label
        and "quinone" in label
        and ("cytochrome c" in label or "cytochrome-c" in label)
        and "h(+)(out)" in label
    )


def _has_transmembrane_ascorbate_ferrireductase_context(reaction: Reaction) -> bool:
    """Return True for cached transmembrane ascorbate ferrireductase labels."""
    label = (reaction.label or "").casefold()
    return (
        "fe(3+)(out)" in label
        and "fe(2+)(out)" in label
        and "ascorbate(in)" in label
        and "monodehydro" in label
        and "ascorbate" in label
    )
