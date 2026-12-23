"""oxo-acid-lyase.

Catalysis of the cleavage of a C-C bond by other means than by hydrolysis or
oxidation, of a 3-hydroxy acid.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import is_aldehyde, is_ketone
from autarch.molecules import (
    CHEBI_ACETYL_COA,
    CHEBI_AMP,
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.lyase import Lyase

CHEBI_5_DEOXYADENOSINE = "CHEBI:17319"
CHEBI_FUMARATE = "CHEBI:29806"
CHEBI_GLUTATHIONE = "CHEBI:131728"
CHEBI_L_METHIONINE = "CHEBI:57844"
CHEBI_PYRUVATE = "CHEBI:15361"


class OxoAcidLyase(Lyase):
    """oxo-acid-lyase.

    Catalysis of the cleavage of a C-C bond by other means than by hydrolysis
    or oxidation, of a 3-hydroxy acid.
    """

    GO_ID = "GO:0016833"
    EC_NUMBER_PREFIX = "4.1.3.-"

    CARBOXYL_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[O;H1,X1-]")
    HYDROXYL_PATTERN = Chem.MolFromSmarts("[O;H1][C;!$(C=O)]")
    CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
    AROMATIC_HYDROXYL_PATTERN = Chem.MolFromSmarts("[OX2H][c]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for non-hydrolytic cleavage of hydroxy-carboxylate substrates."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not oxo-acid lyase chemistry",
            )

        if any(
            participant.chebi_id in {CHEBI_H2O, CHEBI_O2}
            for participant in reaction.left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolytic or oxidative cosubstrates indicate a different reaction class",
            )

        if self._has_radical_sam_wyosine_pyruvate_lyase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Oxo-acid lyase: radical-SAM tRNA wyosine formation "
                    "from pyruvate with CO2 and water release"
                ),
            )

        if any(
            participant.chebi_id in {CHEBI_CO2, CHEBI_H2O2}
            for participant in reaction.right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Carbon dioxide or peroxide products indicate a different lyase/oxidoreductase branch",
            )

        if any(
            participant.chebi_id == CHEBI_GLUTATHIONE
            for participant in reaction.right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Glutathione release indicates C-S lyase chemistry, not oxo-acid C-C cleavage",
            )

        if self._has_nucleotide_fumarate_lyase_context(reaction.right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="AMP/fumarate release indicates C-N lyase chemistry, not oxo-acid C-C cleavage",
            )

        if self._has_dehydro_deoxy_sugar_acid_aldolase_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Dehydro-deoxy sugar-acid pyruvate split indicates aldehyde-lyase chemistry",
            )

        if self._has_aminodeoxychorismate_pyruvate_lyase_context(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Oxo-acid lyase: chorismate-derived pyruvate lyase forming an aminobenzoate product",
            )

        if self._has_succinylbenzoyl_coa_cyclodehydration(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Oxo-acid lyase: aromatizing CoA-thioester "
                    "cyclodehydration to naphthoyl-CoA"
                ),
            )

        left_reactive = [
            participant
            for participant in reaction.left_participants
            if self._has_carbon(participant)
        ]
        right_reactive = [
            participant
            for participant in reaction.right_participants
            if self._has_carbon(participant)
        ]
        if len(left_reactive) != 1 or len(right_reactive) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="Oxo-acid lyases split one hydroxy-acid-like substrate into multiple carbon-containing products",
            )

        substrate = left_reactive[0]
        if not (substrate.is_carboxylic_acid() or substrate.is_thioester()):
            return ClassificationResult(
                is_member=False,
                explanation="No oxo-acid or thioester substrate detected",
            )

        if not self._has_hydroxyl(substrate):
            return ClassificationResult(
                is_member=False,
                explanation="Oxo-acid lyases act on hydroxy-acid substrates",
            )

        single_acid_pyruvate_split = self._has_pyruvate_product(
            right_reactive
        ) and self._has_aldehyde_product(right_reactive)
        if (
            self._carboxyl_count([substrate]) < 2
            and not substrate.is_thioester()
            and not single_acid_pyruvate_split
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Precision-biased oxo-acid lyase rule requires a multi-acid substrate or a hydroxy-thioester",
            )

        if self._has_hydroxyacyl_coa_ketone_split(substrate, right_reactive):
            return ClassificationResult(
                is_member=True,
                explanation="Oxo-acid lyase: hydroxyacyl-CoA split to a ketone and acetyl-CoA",
            )

        if (
            self._carboxyl_count(right_reactive) < 1
            or self._carbonyl_count(right_reactive) < 2
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Products do not show the expected oxo-acid fragmentation signature",
            )

        if self._carbon_count(right_reactive) != self._carbon_count([substrate]):
            return ClassificationResult(
                is_member=False,
                explanation="Carbon skeleton is not conserved across the cleavage",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Oxo-acid lyase: non-hydrolytic C-C bond cleavage of a hydroxy-acid substrate",
        )

    @classmethod
    def _has_hydroxyl(cls, participant: Participant) -> bool:
        """Check for a non-carbonyl hydroxyl group."""
        mol = participant.get_mol()
        if mol is None or cls.HYDROXYL_PATTERN is None:
            return False
        return mol.HasSubstructMatch(cls.HYDROXYL_PATTERN)

    @classmethod
    def _carboxyl_count(cls, participants: list[Participant]) -> int:
        """Count carboxyl groups across participants."""
        return cls._pattern_count(participants, cls.CARBOXYL_PATTERN)

    @classmethod
    def _carbonyl_count(cls, participants: list[Participant]) -> int:
        """Count carbonyl groups across participants."""
        return cls._pattern_count(participants, cls.CARBONYL_PATTERN)

    @staticmethod
    def _has_pyruvate_product(participants: list[Participant]) -> bool:
        """Return whether pyruvate is among the products."""
        return any(
            participant.chebi_id == CHEBI_PYRUVATE for participant in participants
        )

    @staticmethod
    def _has_aldehyde_product(participants: list[Participant]) -> bool:
        """Return whether any product is an aldehyde."""
        return any(
            participant.smiles and is_aldehyde(participant.smiles, participant.chebi_id)
            for participant in participants
        )

    @staticmethod
    def _has_nucleotide_fumarate_lyase_context(
        participants: list[Participant],
    ) -> bool:
        """Detect nucleotide-like fumarate C-N lyase products."""
        product_ids = {participant.chebi_id for participant in participants}
        if CHEBI_FUMARATE not in product_ids:
            return False
        if CHEBI_AMP in product_ids:
            return True
        product_names = " ".join(
            participant.name or "" for participant in participants
        ).lower()
        return "ribosyl" in product_names and "imidazole" in product_names

    @staticmethod
    def _has_aminodeoxychorismate_pyruvate_lyase_context(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect chorismate-derived pyruvate lyases forming aminobenzoates."""
        left_names = " ".join(
            participant.name or "" for participant in left_participants
        ).lower()
        right_names = " ".join(
            participant.name or "" for participant in right_participants
        ).lower()
        return (
            "chorismate" in left_names
            and any(
                participant.chebi_id == CHEBI_PYRUVATE
                for participant in right_participants
            )
            and ("aminobenzoate" in right_names or "anthranilate" in right_names)
        )

    @staticmethod
    def _has_dehydro_deoxy_sugar_acid_aldolase_context(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect adjacent dehydro-deoxy sugar-acid aldolase chemistry."""
        if not any(
            participant.chebi_id == CHEBI_PYRUVATE for participant in right_participants
        ):
            return False
        left_names = " ".join(
            participant.name or "" for participant in left_participants
        ).lower()
        return "dehydro-3-deoxy" in left_names

    @classmethod
    def _has_succinylbenzoyl_coa_cyclodehydration(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect succinylbenzoyl-CoA aromatizing cyclodehydration."""
        if not any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.right_participants
        ):
            return False
        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id != CHEBI_H_PLUS
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in {CHEBI_H_PLUS, CHEBI_H2O}
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return False

        substrate = left_core[0]
        product = right_core[0]
        return cls._is_aromatizing_coa_thioester_cyclodehydration(
            substrate,
            product,
        )

    @classmethod
    def _has_radical_sam_wyosine_pyruvate_lyase(
        cls,
        reaction: Reaction,
    ) -> bool:
        """Detect radical-SAM pyruvate addition during tRNA wyosine formation."""
        if any(
            participant.chebi_id in {CHEBI_O2, CHEBI_H2O2, CHEBI_SAH}
            for participant in reaction.left_participants + reaction.right_participants
        ):
            return False
        if not cls._has_trna_wyosine_context(reaction):
            return False
        if cls._participant_id_count(reaction.left_participants, CHEBI_PYRUVATE) != 1:
            return False
        if cls._participant_id_count(reaction.left_participants, CHEBI_SAM) != 1:
            return False
        for required_product in (
            CHEBI_5_DEOXYADENOSINE,
            CHEBI_L_METHIONINE,
            CHEBI_CO2,
            CHEBI_H2O,
        ):
            if (
                cls._participant_id_count(reaction.right_participants, required_product)
                != 1
            ):
                return False

        left_core = cls._core_participants_excluding(
            reaction.left_participants,
            {CHEBI_H_PLUS, CHEBI_PYRUVATE, CHEBI_SAM},
        )
        right_core = cls._core_participants_excluding(
            reaction.right_participants,
            {
                CHEBI_H_PLUS,
                CHEBI_5_DEOXYADENOSINE,
                CHEBI_L_METHIONINE,
                CHEBI_CO2,
                CHEBI_H2O,
            },
        )
        left_structures = cls._structured_participants(left_core)
        right_structures = cls._structured_participants(right_core)
        if len(left_structures) != 1 or len(right_structures) != 1:
            return False
        if cls._atom_profile(
            cls._core_participants_excluding(
                reaction.left_participants,
                {CHEBI_H_PLUS},
            )
        ) != cls._atom_profile(
            cls._core_participants_excluding(
                reaction.right_participants,
                {CHEBI_H_PLUS},
            )
        ):
            return False

        substrate = left_structures[0]
        product = right_structures[0]
        return cls._is_methylguanosine_trna_substrate(
            substrate
        ) and cls._is_demethylwyosine_trna_product(product, substrate)

    @staticmethod
    def _has_trna_wyosine_context(reaction: Reaction) -> bool:
        """Return true when labels expose the tRNA wyosine conversion."""
        text = " ".join(
            [
                reaction.label or "",
                *(
                    participant.name or ""
                    for participant in reaction.left_participants
                    + reaction.right_participants
                ),
            ]
        ).casefold()
        return (
            "trna" in text and "methylguanosine" in text and "demethylwyosine" in text
        )

    @classmethod
    def _is_aromatizing_coa_thioester_cyclodehydration(
        cls,
        substrate: Participant,
        product: Participant,
    ) -> bool:
        """Return true for CoA-thioester cyclodehydration to a phenolic arene."""
        substrate_aromatic_atoms = cls._aromatic_atom_count(substrate)
        product_aromatic_atoms = cls._aromatic_atom_count(product)
        return (
            substrate.is_thioester()
            and product.is_thioester()
            and cls._atom_count(substrate, 6) == cls._atom_count(product, 6)
            and cls._atom_count(substrate, 8) == cls._atom_count(product, 8) + 1
            and cls._atom_count(substrate, 15) >= 3
            and cls._atom_count(product, 15) >= 3
            and cls._atom_count(substrate, 16) == cls._atom_count(product, 16) >= 1
            and cls._carboxyl_count([substrate]) >= 1
            and cls._carboxyl_count([product]) == 0
            and product_aromatic_atoms >= substrate_aromatic_atoms + 4
            and product_aromatic_atoms >= 10
            and cls._pattern_count([product], cls.AROMATIC_HYDROXYL_PATTERN) >= 2
        )

    @classmethod
    def _is_methylguanosine_trna_substrate(cls, participant: Participant) -> bool:
        """Return true for the methylguanosine tRNA nucleoside scaffold."""
        return (
            cls._atom_count(participant, 6) == 11
            and cls._atom_count(participant, 7) == 5
            and cls._atom_count(participant, 8) == 7
            and cls._atom_count(participant, 15) == 1
            and cls._atom_count(participant, 16) == 0
            and cls._carboxyl_count([participant]) == 0
            and cls._aromatic_atom_count(participant) >= 9
        )

    @classmethod
    def _is_demethylwyosine_trna_product(
        cls,
        product: Participant,
        substrate: Participant,
    ) -> bool:
        """Return true for the ring-expanded demethylwyosine tRNA product."""
        return (
            cls._atom_count(product, 6) == cls._atom_count(substrate, 6) + 2
            and cls._atom_count(product, 7) == cls._atom_count(substrate, 7)
            and cls._atom_count(product, 8) == cls._atom_count(substrate, 8)
            and cls._atom_count(product, 15) == cls._atom_count(substrate, 15)
            and cls._atom_count(product, 16) == 0
            and cls._carboxyl_count([product]) == 0
            and cls._aromatic_atom_count(product)
            >= cls._aromatic_atom_count(substrate) + 3
        )

    @staticmethod
    def _has_hydroxyacyl_coa_ketone_split(
        substrate: Participant,
        products: list[Participant],
    ) -> bool:
        """Detect hydroxyacyl-CoA cleavage to acetyl-CoA plus a ketone."""
        if not substrate.is_thioester():
            return False
        if not any(
            participant.chebi_id == CHEBI_ACETYL_COA for participant in products
        ):
            return False
        return any(
            participant.chebi_id != CHEBI_ACETYL_COA
            and participant.smiles
            and is_ketone(participant.smiles, participant.chebi_id)
            for participant in products
        )

    @staticmethod
    def _participant_id_count(participants: list[Participant], chebi_id: str) -> int:
        """Return stoichiometric count for participants with a ChEBI identifier."""
        return sum(
            max(participant.count, 1)
            for participant in participants
            if participant.chebi_id == chebi_id
        )

    @staticmethod
    def _core_participants_excluding(
        participants: list[Participant],
        excluded_ids: set[str],
    ) -> list[Participant]:
        """Remove selected bookkeeping participants from one reaction side."""
        return [
            participant
            for participant in participants
            if participant.chebi_id not in excluded_ids
        ]

    @staticmethod
    def _structured_participants(participants: list[Participant]) -> list[Participant]:
        """Return participants with a usable molecule structure."""
        return [participant for participant in participants if participant.get_mol()]

    @classmethod
    def _atom_profile(cls, participants: list[Participant]) -> tuple[int, ...]:
        """Return a stoichiometric heavy-atom profile."""
        return tuple(
            sum(
                cls._atom_count(participant, atomic_number) * max(participant.count, 1)
                for participant in participants
            )
            for atomic_number in (6, 7, 8, 15, 16)
        )

    @classmethod
    def _pattern_count(
        cls, participants: list[Participant], pattern: Chem.Mol | None
    ) -> int:
        """Count SMARTS matches across participants."""
        if pattern is None:
            return 0
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += len(mol.GetSubstructMatches(pattern)) * max(participant.count, 1)
        return total

    @staticmethod
    def _atom_count(participant: Participant, atomic_number: int) -> int:
        """Count atoms of one element in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)

    @staticmethod
    def _aromatic_atom_count(participant: Participant) -> int:
        """Count aromatic atoms in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetIsAromatic())

    @staticmethod
    def _has_carbon(participant: Participant) -> bool:
        """Check whether a participant has at least one carbon atom."""
        mol = participant.get_mol()
        if mol is None:
            return False
        return any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())

    @staticmethod
    def _carbon_count(participants: list[Participant]) -> int:
        """Count carbon atoms across participants."""
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
        return total
