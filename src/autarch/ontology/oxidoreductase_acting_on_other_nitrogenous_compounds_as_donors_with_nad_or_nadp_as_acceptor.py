"""oxidoreductase acting on other nitrogenous compounds as donors with NAD or NADP as acceptor.

Catalysis of an oxidation-reduction (redox) reaction in which a nitrogenous
 group, excluding NH and NH2 groups, acts as a hydrogen or electron donor and
 reduces NAD or NADP.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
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
)
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh2_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor,
)


class OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor(
    Oxidoreductase
):
    """oxidoreductase acting on other nitrogenous compounds as donors with NAD or NADP as acceptor.

    Catalysis of an oxidation-reduction (redox) reaction in which a
    nitrogenous group, excluding NH and NH2 groups, acts as a hydrogen or
    electron donor and reduces NAD or NADP.
    """

    GO_ID = "GO:0046857"
    EC_NUMBER_PREFIX = "1.7.1.-"
    OXIDIZED_NICOTINAMIDES = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
    REDUCED_NICOTINAMIDES = {CHEBI_NADH, CHEBI_NADPH}
    SPECTATOR_CHEBIS = (
        OXIDIZED_NICOTINAMIDES
        | REDUCED_NICOTINAMIDES
        | {CHEBI_H2O, CHEBI_H_PLUS}
    )
    INORGANIC_NITROGEN_OXIDES = {
        "CHEBI:16301",  # nitrite
        "CHEBI:17632",  # nitrate
        "CHEBI:15429",  # hydroxylamine
        "CHEBI:16480",  # nitric oxide
        "CHEBI:17045",  # nitrous oxide
    }
    N_O_PATTERN = Chem.MolFromSmarts("[N;!R]-[O]")
    N_OXIDE_PATTERN = Chem.MolFromSmarts("[n+][O-]")
    AZO_PATTERN = Chem.MolFromSmarts("[N]=[N]")
    AZOXY_PATTERN = Chem.MolFromSmarts("[N]-[N]=[O]")
    NITRILE_PATTERN = Chem.MolFromSmarts("[C]#N")
    NITRO_PATTERN = Chem.MolFromSmarts("[N+](=O)[O-]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for NAD(P)-linked oxidation of non-CH-N nitrogenous donors."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not a nitrogenous-compound oxidoreductase",
            )

        if self._has_external_oxidant(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="External oxygen/peroxide oxidant indicates a different oxidoreductase branch",
            )

        if not self._has_nicotinamide_pair(reaction.left_participants, reaction.right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires NAD(+) or NADP(+) reduced across the reaction",
            )

        if self._has_nitrile_forming_redox(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="NAD(P)-linked nitrogenous redox forming a nitrile product",
            )

        ch_nh = OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor()
        if ch_nh.check_membership_impl(reaction).is_member:
            return ClassificationResult(
                is_member=False,
                explanation="Classified more specifically as a CH-NH oxidoreductase",
            )

        ch_nh2 = OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor()
        if ch_nh2.check_membership_impl(reaction).is_member:
            return ClassificationResult(
                is_member=False,
                explanation="Classified more specifically as a CH-NH2 oxidoreductase",
            )

        reactive = [
            participant
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id not in self.SPECTATOR_CHEBIS
        ]
        nitrogenous = [participant for participant in reactive if self._nitrogen_count(participant) > 0]
        if not nitrogenous:
            return ClassificationResult(
                is_member=False,
                explanation="No substantive nitrogen-containing participants remain after removing cofactors",
            )

        if self._has_ammonium_incorporating_nucleotide_redox(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "NAD(P)-linked nitrogenous redox incorporating ammonium "
                    "into a phosphorylated nucleobase"
                ),
            )

        if self._has_other_nitrogenous_redox_signature(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="NAD(P)-linked oxidoreduction of a non-CH-N/NH2 nitrogenous donor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No qualifying non-CH-N nitrogenous redox signature detected",
        )

    @classmethod
    def _has_nicotinamide_pair(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_oxidized = cls._count_chebis(left, cls.OXIDIZED_NICOTINAMIDES)
        right_reduced = cls._count_chebis(right, cls.REDUCED_NICOTINAMIDES)
        left_reduced = cls._count_chebis(left, cls.REDUCED_NICOTINAMIDES)
        right_oxidized = cls._count_chebis(right, cls.OXIDIZED_NICOTINAMIDES)
        return left_oxidized in {1, 2, 3} and left_oxidized == right_reduced and left_reduced == 0 and right_oxidized == 0

    @staticmethod
    def _count_chebis(participants: list[Participant], chebis: set[str]) -> int:
        return sum(max(participant.count, 1) for participant in participants if participant.chebi_id in chebis)

    @staticmethod
    def _has_external_oxidant(reaction: Reaction) -> bool:
        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        return CHEBI_O2 in chebis or CHEBI_H2O2 in chebis

    @classmethod
    def _has_other_nitrogenous_redox_signature(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Return true when a nitrogen redox moiety changes across NAD(P) reduction."""
        if cls._count_chebis(
            left_participants,
            cls.INORGANIC_NITROGEN_OXIDES,
        ) != cls._count_chebis(right_participants, cls.INORGANIC_NITROGEN_OXIDES):
            return True

        nitrogen_redox_patterns = (
            cls.N_O_PATTERN,
            cls.N_OXIDE_PATTERN,
            cls.AZO_PATTERN,
            cls.AZOXY_PATTERN,
            cls.NITRO_PATTERN,
        )
        for pattern in nitrogen_redox_patterns:
            if cls._pattern_count(left_participants, pattern) != cls._pattern_count(
                right_participants,
                pattern,
            ):
                return True
        return False

    @classmethod
    def _has_nitrile_forming_redox(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Return true when a nitrogenous redox step forms a nitrile."""
        return cls._pattern_count(
            right_participants,
            cls.NITRILE_PATTERN,
        ) > cls._pattern_count(left_participants, cls.NITRILE_PATTERN)

    @classmethod
    def _has_ammonium_incorporating_nucleotide_redox(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Return true for ammonium incorporation into a phosphorylated nucleobase."""
        if not any(
            participant.chebi_id in {CHEBI_NH3, CHEBI_NH4}
            for participant in left_participants
        ):
            return False

        excluded_chebis = cls.SPECTATOR_CHEBIS | {CHEBI_NH3, CHEBI_NH4}
        left_organics = cls._organic_participants(left_participants, excluded_chebis)
        right_organics = cls._organic_participants(right_participants, excluded_chebis)
        if len(left_organics) != 1 or len(right_organics) != 1:
            return False

        left = left_organics[0]
        right = right_organics[0]
        return (
            cls._atom_count(left, 6) == cls._atom_count(right, 6)
            and cls._atom_count(left, 15) == cls._atom_count(right, 15)
            and cls._atom_count(left, 15) > 0
            and cls._atom_count(right, 7) > cls._atom_count(left, 7)
        )

    @classmethod
    def _organic_participants(
        cls,
        participants: list[Participant],
        excluded_chebis: set[str],
    ) -> list[Participant]:
        """Return carbon-containing participants after removing cofactors."""
        return [
            participant
            for participant in participants
            if participant.chebi_id not in excluded_chebis
            and cls._atom_count(participant, 6) > 0
        ]

    @classmethod
    def _pattern_count(cls, participants: list[Participant], pattern: Chem.Mol | None) -> int:
        """Count SMARTS matches across participants with stoichiometry."""
        if pattern is None:
            return 0
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is not None:
                total += len(mol.GetSubstructMatches(pattern)) * max(participant.count, 1)
        return total

    @classmethod
    def _nitrogen_count(cls, participant: Participant) -> int:
        return cls._atom_count(participant, 7)

    @staticmethod
    def _atom_count(participant: Participant, atomic_num: int) -> int:
        """Return an atom count with participant stoichiometry applied."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        atoms = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_num)
        return atoms * max(participant.count, 1)

    @staticmethod
    def _has_pattern(participant: Participant, pattern: Chem.Mol | None) -> bool:
        if pattern is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(pattern)
