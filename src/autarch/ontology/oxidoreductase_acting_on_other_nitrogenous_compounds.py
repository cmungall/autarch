"""Oxidoreductase acting on other nitrogenous compounds as donors.

EC 1.7: Oxidoreductases acting on nitrogenous compounds as donors,
excluding CH-NH2 (EC 1.4) and CH-NH (EC 1.5) groups.

These enzymes catalyze redox reactions on nitrogen oxide species:
- Nitrite oxidase: NO2- → NO3-
- Nitrate reductase: NO3- → NO2-
- Hydroxylamine reductase: NH2OH → NH3
- Nitric oxide reductase: NO → N2O
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_FMN,
    CHEBI_FMNH2,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
)
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.oxidoreductase_acting_on_other_nitrogenous_compounds_as_donors_with_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor,
)

# Nitrogen oxide species (EC 1.7 donors/products)
CHEBI_NITRITE = "CHEBI:16301"        # NO2-
CHEBI_NITRATE = "CHEBI:17632"        # NO3-
CHEBI_HYDROXYLAMINE = "CHEBI:15429"  # NH2OH
CHEBI_NITRIC_OXIDE = "CHEBI:16480"   # NO
CHEBI_NITROUS_OXIDE = "CHEBI:17045"  # N2O
CHEBI_DINITROGEN = "CHEBI:17997"     # N2
CHEBI_FE_II = "CHEBI:29033"
CHEBI_FE_III = "CHEBI:29034"
CHEBI_FERREDOXIN_OXIDIZED = "CHEBI:33737"
CHEBI_FERREDOXIN_REDUCED = "CHEBI:33738"

NITROGEN_OXIDE_SPECIES = {
    CHEBI_NITRITE,
    CHEBI_NITRATE,
    CHEBI_HYDROXYLAMINE,
    CHEBI_NITRIC_OXIDE,
    CHEBI_NITROUS_OXIDE,
    CHEBI_DINITROGEN,
}

NITROGEN_REDOX_SPECIES = (
    (NITROGEN_OXIDE_SPECIES - {CHEBI_DINITROGEN})
    | {CHEBI_NH3, CHEBI_NH4}
)
AUXILIARY_REDUCED_OXYGENASE_DONORS = {
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_FADH2,
    CHEBI_FMNH2,
    "CHEBI:58307",  # reduced FMN synonym used in some RHEA rows
}
AUXILIARY_OXIDIZED_OXYGENASE_PRODUCTS = {
    CHEBI_NAD_PLUS,
    CHEBI_NADP_PLUS,
    CHEBI_FAD,
    CHEBI_FMN,
}
ORGANIC_N_OXIDE_PATTERN = Chem.MolFromSmarts("[N+][O-]")


class OxidoreductaseActingOnOtherNitrogenousCompounds(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which a nitrogenous group, excluding NH and NH2 groups, acts as a hydrogen or electron donor and reduces a hydrogen or electron acceptor.

    EC 1.7.x.x includes:
    - Nitrite oxidase: nitrite + acceptor = nitrate + reduced acceptor
    - Nitrate reductase: nitrate + donor = nitrite + oxidized donor
    - Hydroxylamine reductase: hydroxylamine + acceptor = NH3 + oxidized acceptor
    - Nitric oxide reductase: NO + donor = N2O + oxidized donor

    Examples:
    - nitrite + NAD+ + H2O = nitrate + NADH + H+
    - hydroxylamine + acceptor = NH3 + H2O + oxidized acceptor
    - 2 NO + 2 ferrocytochrome c = N2O + H2O + 2 ferricytochrome c
    """

    GO_ID = "GO:0016661"  # oxidoreductase activity, acting on other nitrogenous compounds as donors
    EC_NUMBER_PREFIX = "1.7.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on nitrogenous compounds.

        Strategy:
        1. Must be an oxidoreductase (parent class check)
        2. Must involve nitrogen oxide species (nitrite, nitrate, hydroxylamine, NO, N2O)
        3. Exclude reactions where ammonia/ammonium is the only nitrogen species
           (those are CH-NH2 oxidoreductases, EC 1.4)
        """
        nad_child_result = (
            OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor()
            .check_membership_impl(reaction)
        )
        if nad_child_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nitrogenous compound oxidoreductase: "
                    f"{nad_child_result.explanation}"
                ),
            )

        if self._is_atp_dependent_dinitrogen_reduction(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent dinitrogen reduction is handled by the nitrogenase branch",
            )

        if self._is_auxiliary_oxygenase(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="O2 plus reduced nicotinamide/flavin indicates an oxygenase branch",
            )

        if self._has_iron_sulfur_nitrogen_conversion(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Nitrogenous compound oxidoreductase: nitrogen species coupled to ferredoxin redox",
            )

        if self._has_cytochrome_n_oxide_conversion(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Nitrogenous compound oxidoreductase: cytochrome-linked organic N-oxide formation",
            )

        # First check if it's an oxidoreductase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        all_participants = reaction.left_participants + reaction.right_participants

        # Check for nitrogen oxide species
        nitrogen_species_found = [
            p.chebi_id for p in all_participants
            if p.chebi_id in NITROGEN_OXIDE_SPECIES
        ]

        if nitrogen_species_found:
            return ClassificationResult(
                is_member=True,
                explanation=f"Nitrogenous compound oxidoreductase: nitrogen oxide species present ({', '.join(nitrogen_species_found)})"
            )

        # Also check reaction label for nitrogen compound keywords
        label_lower = reaction.label.lower() if reaction.label else ""
        nitrogen_keywords = [
            "nitrite",
            "nitrate",
            "hydroxylamine",
            "nitric oxide",
            "nitrous oxide",
        ]
        matched_keywords = [kw for kw in nitrogen_keywords if kw in label_lower]

        if matched_keywords:
            return ClassificationResult(
                is_member=True,
                explanation=f"Nitrogenous compound oxidoreductase: label contains {', '.join(matched_keywords)}"
            )

        return ClassificationResult(
            is_member=False,
            explanation="No nitrogen oxide species (nitrite, nitrate, hydroxylamine, NO, N2O) detected"
        )

    @classmethod
    def _is_atp_dependent_dinitrogen_reduction(cls, reaction: Reaction) -> bool:
        """Return true for nitrogenase-style ATP-dependent N2 reduction."""
        left_ids = cls._participant_ids(reaction.left_participants)
        right_ids = cls._participant_ids(reaction.right_participants)
        return (
            CHEBI_DINITROGEN in left_ids
            and CHEBI_ATP in left_ids
            and CHEBI_ADP in right_ids
            and (CHEBI_NH3 in right_ids or CHEBI_NH4 in right_ids)
        )

    @classmethod
    def _is_auxiliary_oxygenase(cls, reaction: Reaction) -> bool:
        """Return true when O2 is paired with NAD(P)H or reduced flavin."""
        left_ids = cls._participant_ids(reaction.left_participants)
        right_ids = cls._participant_ids(reaction.right_participants)
        return (
            CHEBI_O2 in left_ids
            and bool(left_ids & AUXILIARY_REDUCED_OXYGENASE_DONORS)
            and bool(right_ids & AUXILIARY_OXIDIZED_OXYGENASE_PRODUCTS)
        )

    @classmethod
    def _has_iron_sulfur_nitrogen_conversion(cls, reaction: Reaction) -> bool:
        """Return true for ferredoxin-coupled nitrogen species oxidation/reduction."""
        left_ids = cls._participant_ids(reaction.left_participants)
        right_ids = cls._participant_ids(reaction.right_participants)
        has_iron_sulfur_pair = (
            CHEBI_FERREDOXIN_OXIDIZED in left_ids
            and CHEBI_FERREDOXIN_REDUCED in right_ids
        ) or (
            CHEBI_FERREDOXIN_REDUCED in left_ids
            and CHEBI_FERREDOXIN_OXIDIZED in right_ids
        )
        return has_iron_sulfur_pair and cls._has_nitrogen_species_change(
            reaction.left_participants,
            reaction.right_participants,
        )

    @classmethod
    def _has_cytochrome_n_oxide_conversion(cls, reaction: Reaction) -> bool:
        """Return true for cytochrome-linked organic N-oxide formation."""
        if "cytochrome" not in (reaction.label or "").lower():
            return False
        left_ids = cls._participant_ids(reaction.left_participants)
        right_ids = cls._participant_ids(reaction.right_participants)
        return (
            CHEBI_FE_III in left_ids
            and CHEBI_FE_II in right_ids
            and cls._organic_n_oxide_count(reaction.right_participants)
            > cls._organic_n_oxide_count(reaction.left_participants)
        )

    @classmethod
    def _has_nitrogen_species_change(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        return any(
            cls._count_chebi(left_participants, chebi_id)
            != cls._count_chebi(right_participants, chebi_id)
            for chebi_id in NITROGEN_REDOX_SPECIES
        )

    @classmethod
    def _organic_n_oxide_count(cls, participants: list[Participant]) -> int:
        if ORGANIC_N_OXIDE_PATTERN is None:
            return 0
        total = 0
        for participant in participants:
            if cls._atom_count(participant, 6) == 0:
                continue
            mol = participant.get_mol()
            if mol is not None:
                total += len(mol.GetSubstructMatches(ORGANIC_N_OXIDE_PATTERN)) * max(
                    participant.count,
                    1,
                )
        return total

    @staticmethod
    def _participant_ids(participants: list[Participant]) -> set[str]:
        return {
            participant.chebi_id
            for participant in participants
            if participant.chebi_id
        }

    @staticmethod
    def _count_chebi(participants: list[Participant], chebi_id: str) -> int:
        return sum(
            max(participant.count, 1)
            for participant in participants
            if participant.chebi_id == chebi_id
        )

    @staticmethod
    def _atom_count(participant: Participant, atomic_num: int) -> int:
        mol = participant.get_mol()
        if mol is None:
            return 0
        atoms = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_num)
        return atoms * max(participant.count, 1)
