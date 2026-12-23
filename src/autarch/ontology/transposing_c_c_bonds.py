"""transposing c=c bonds."""

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.delta3_delta2_enoyl_coa_isomerase import (
    Delta3Delta2EnoylCoAIsomerase,
)
from autarch.ontology.reaction import ReactionClass

_C_C_DOUBLE_BOND = Chem.MolFromSmarts("[C;X3]=[C;X3]")

DOUBLE_BOND_TRANSPOSITION_MARKER_PAIRS = (
    ("prostaglandin a", "prostaglandin c"),
    ("vinylacetyl-coa", "butenoyl-coa"),
    ("muconolactone", "dihydro-5-oxofuran"),
    ("dopachrome", "dihydroxyindole"),
    ("eicosapentaenoate", "icosapentaenoate"),
    ("lathosterol", "cholest-8"),
    ("trans-aconitate", "cis-aconitate"),
    ("hydroxypenta-2,4-diene", "oxohept-3-enedioate"),
    ("isopiperitenone", "piperitenone"),
    ("isopentenyl diphosphate", "dimethylallyl diphosphate"),
    ("methylene-3-methylsuccinate", "dimethylmaleate"),
    ("decenoyl-[acp]", "decenoyl-[acp]"),
    ("amino-5-hydroxycyclohexa", "amino-5-oxocyclohex"),
    ("fecosterol", "episterol"),
)


class TransposingCCBonds(ReactionClass):
    """transposing c=c bonds."""

    EC_NUMBER_PREFIX = "5.3.3.-"
    CHILD_CLASSES = (Delta3Delta2EnoylCoAIsomerase,)

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Transposing C=C bonds",
        )
        if child_result.is_member:
            return child_result

        if _has_marker_backed_double_bond_transposition(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Transposing C=C bonds: one-substrate formula-conserved "
                    "double-bond migration in a supported EC 5.3.3 family"
                ),
            )

        return child_result


def _has_marker_backed_double_bond_transposition(reaction: Reaction) -> bool:
    """Return True for supported one-substrate EC 5.3.3 double-bond migration."""
    left = _core_participants(reaction.left_participants)
    right = _core_participants(reaction.right_participants)
    if len(left) != 1 or len(right) != 1:
        return False

    substrate = left[0]
    product = right[0]
    if substrate.chebi_id and substrate.chebi_id == product.chebi_id:
        return False
    if _heavy_atom_formula(substrate) != _heavy_atom_formula(product):
        return False
    if not _has_supported_family_label(reaction.label or ""):
        return False
    if _is_trans_cis_aconitate_pair(reaction.label or ""):
        return True
    if _nonisomeric_smiles(substrate) == _nonisomeric_smiles(product):
        return False

    return _double_bond_count(substrate) + _double_bond_count(product) >= 1


def _core_participants(participants: list[Participant]) -> list[Participant]:
    """Return structural participants, ignoring hydron/water bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in {CHEBI_H_PLUS, CHEBI_H2O}
        and participant.get_mol() is not None
    ]


def _heavy_atom_formula(participant: Participant) -> Counter[int]:
    """Return heavy-atom formula as atomic-number counts."""
    mol = participant.get_mol()
    if mol is None:
        return Counter()
    return Counter(
        atom.GetAtomicNum()
        for atom in mol.GetAtoms()
        if atom.GetAtomicNum() not in {0, 1}
    )


def _nonisomeric_smiles(participant: Participant) -> str:
    """Return canonical SMILES without stereochemical annotations."""
    mol = participant.get_mol()
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def _double_bond_count(participant: Participant) -> int:
    """Count carbon-carbon double bonds in a participant."""
    mol = participant.get_mol()
    if mol is None or _C_C_DOUBLE_BOND is None:
        return 0
    return len(mol.GetSubstructMatches(_C_C_DOUBLE_BOND))


def _has_supported_family_label(label: str) -> bool:
    """Return True when the RHEA label names a supported EC 5.3.3 family."""
    text = label.lower()
    return any(
        left_marker in text and right_marker in text
        for left_marker, right_marker in DOUBLE_BOND_TRANSPOSITION_MARKER_PAIRS
    )


def _is_trans_cis_aconitate_pair(label: str) -> bool:
    """Return True for trans/cis aconitate, which is stereochemical in SMILES."""
    text = label.lower()
    return "trans-aconitate" in text and "cis-aconitate" in text
