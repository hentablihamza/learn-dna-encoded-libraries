"""Shared building blocks and helper functions for the toy DNA-encoded library.

Everything in this file is deliberately small. The same four building blocks
per cycle are reused across every notebook so that the 64-member toy library
stays identical from synthesis all the way to hit calling. Numbers that come
out of the screening and sequencing helpers are simulated, not measured, and
the functions that produce them say so in their docstrings.
"""

from itertools import product

from rdkit import Chem
from rdkit.Chem import Descriptors


# Each building block carries:
#   id    - short label used in tables (A1, B2, ...)
#   name  - the common chemical name
#   frag  - the SMILES fragment contributed to the assembled molecule
#   tag   - the DNA codon that records this block in the barcode
#
# Cycle 1 blocks are amines, cycle 2 blocks are diacids, and cycle 3 blocks
# are capping amines. One amide bond joins cycle 1 to cycle 2, a second amide
# bond joins cycle 2 to cycle 3, so each product is a simple bis-amide.

CYCLE1 = [
    {"id": "A1", "name": "methylamine",      "frag": "C",            "tag": "AAGT"},
    {"id": "A2", "name": "benzylamine",      "frag": "c1ccccc1C",    "tag": "ACTG"},
    {"id": "A3", "name": "cyclohexylamine",  "frag": "C1CCCCC1",     "tag": "AGCA"},
    {"id": "A4", "name": "phenethylamine",   "frag": "c1ccccc1CC",   "tag": "ATGC"},
]

CYCLE2 = [
    {"id": "B1", "name": "succinic acid",    "frag": "CC",           "tag": "CAAT"},
    {"id": "B2", "name": "glutaric acid",    "frag": "CCC",          "tag": "CCGA"},
    {"id": "B3", "name": "adipic acid",      "frag": "CCCC",         "tag": "CGTC"},
    {"id": "B4", "name": "diglycolic acid",  "frag": "COC",          "tag": "CTAG"},
]

CYCLE3 = [
    {"id": "C1", "name": "ethylamine",       "frag": "CC",           "tag": "GATC"},
    {"id": "C2", "name": "propylamine",      "frag": "CCC",          "tag": "GCAT"},
    {"id": "C3", "name": "2-aminoethanol",   "frag": "CCO",          "tag": "GGTA"},
    {"id": "C4", "name": "aniline",          "frag": "c1ccccc1",     "tag": "GTCG"},
]

# Short constant primer regions that flank the three codons in a real barcode.
PRIMER_5 = "GGGACT"
PRIMER_3 = "AGTCCC"
TAG_LEN = 4

# Fast lookups from id -> block, built once at import.
BY_ID = {b["id"]: b for cyc in (CYCLE1, CYCLE2, CYCLE3) for b in cyc}
# Lookup from codon -> id, split per cycle so decoding is unambiguous.
TAG_TO_ID = {
    1: {b["tag"]: b["id"] for b in CYCLE1},
    2: {b["tag"]: b["id"] for b in CYCLE2},
    3: {b["tag"]: b["id"] for b in CYCLE3},
}


def assemble_smiles(id1, id2, id3):
    """Join one block from each cycle into a bis-amide and return canonical SMILES."""
    r1 = BY_ID[id1]["frag"]
    x = BY_ID[id2]["frag"]
    r3 = BY_ID[id3]["frag"]
    raw = f"{r1}NC(=O){x}C(=O)N{r3}"
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        raise ValueError(f"could not parse assembled SMILES: {raw}")
    return Chem.MolToSmiles(mol)


def build_barcode(id1, id2, id3):
    """Concatenate the three codons between the two primers into one DNA strand."""
    return (
        PRIMER_5
        + BY_ID[id1]["tag"]
        + BY_ID[id2]["tag"]
        + BY_ID[id3]["tag"]
        + PRIMER_3
    )


def decode_barcode(barcode):
    """Read a barcode back to its three building-block ids (reverse of build_barcode)."""
    core = barcode[len(PRIMER_5): len(barcode) - len(PRIMER_3)]
    codons = [core[i:i + TAG_LEN] for i in range(0, len(core), TAG_LEN)]
    if len(codons) != 3:
        raise ValueError(f"expected 3 codons, found {len(codons)} in {barcode}")
    id1 = TAG_TO_ID[1][codons[0]]
    id2 = TAG_TO_ID[2][codons[1]]
    id3 = TAG_TO_ID[3][codons[2]]
    return id1, id2, id3


def enumerate_library():
    """Return every member of the 4x4x4 toy library as a list of dict rows."""
    rows = []
    for b1, b2, b3 in product(CYCLE1, CYCLE2, CYCLE3):
        id1, id2, id3 = b1["id"], b2["id"], b3["id"]
        smi = assemble_smiles(id1, id2, id3)
        rows.append({
            "mol_id": f"{id1}-{id2}-{id3}",
            "cycle1": id1,
            "cycle2": id2,
            "cycle3": id3,
            "smiles": smi,
            "mw": round(Descriptors.MolWt(Chem.MolFromSmiles(smi)), 1),
            "barcode": build_barcode(id1, id2, id3),
        })
    return rows


# ---------------------------------------------------------------------------
# Simulated biology.
#
# A real screen measures how tightly each molecule sticks to a protein. We do
# not have a protein, so we invent a tidy rule instead: aromatic groups score
# well, as if the toy target had a flat, greasy pocket that likes flat rings.
# These contributions are made up for teaching and are not measured values.
# ---------------------------------------------------------------------------

AFFINITY_CONTRIB = {
    # cycle 1 amines
    "A1": 0.0, "A2": 1.0, "A3": 0.2, "A4": 0.8,
    # cycle 2 diacids
    "B1": 0.0, "B2": 0.3, "B3": 0.6, "B4": 0.0,
    # cycle 3 caps
    "C1": 0.0, "C2": 0.0, "C3": 0.3, "C4": 1.2,
}


def simulate_true_affinity(id1, id2, id3):
    """Return the invented 'true' binding score for one molecule (higher = tighter).

    Deterministic and made up: it adds up the contribution of each block.
    Used as ground truth so later notebooks can check whether a noisy screen
    recovers the molecules that are supposed to bind.
    """
    return (
        AFFINITY_CONTRIB[id1]
        + AFFINITY_CONTRIB[id2]
        + AFFINITY_CONTRIB[id3]
    )


def is_true_binder(id1, id2, id3, threshold=1.5):
    """Label a molecule a binder when its simulated affinity clears the threshold."""
    return simulate_true_affinity(id1, id2, id3) >= threshold
