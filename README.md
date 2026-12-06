# learn-dna-encoded-libraries

A hands-on walkthrough of how DNA-encoded libraries (DELs) work, built around one
tiny toy library you can follow by hand. The goal is understanding, not research:
every step runs in a second or two on a laptop, and the whole story uses the same
64 molecules from start to finish.

## What is a DNA-encoded library?

A DEL is a large mixture of small molecules in which every molecule is chemically
tied to a short strand of DNA that records how that molecule was made. The library
is assembled by split-and-pool combinatorial chemistry: you split a pool of
building blocks, add a different reagent to each portion along with a DNA codon
that names it, then recombine and repeat for a few cycles. Three cycles of a few
hundred building blocks each produce millions to billions of distinct compounds in
a single tube. To find binders you wash the whole mixture over an immobilised
protein, rinse away what does not stick, then PCR-amplify and sequence the DNA that
remains. Molecules that bind show up as DNA barcodes that are enriched compared with
a no-protein control. One experiment therefore interrogates an enormous library at
once, which is why the technique has become a staple of early drug discovery.

## How to run

```bash
python -m venv venv
source venv/bin/activate      # on Windows: venv\Scripts\activate
pip install -r requirements.txt
jupyter lab                   # or: jupyter notebook
```

Open the notebooks in order. Each one is self-contained but assumes you have read
the earlier ones, and they all share the building blocks and helper functions in
`del_toy.py`.

## The notebooks

| # | Notebook | What it covers |
|---|----------|----------------|
| 0 | `00_what_is_a_del.ipynb` | The screening problem and the barcode idea, in plain language |
| 1 | `01_building_blocks_and_split_pool.ipynb` | Split-and-pool synthesis; enumerating the 64-molecule toy library |
| 2 | `02_the_dna_barcode.ipynb` | Assigning DNA codons and decoding a barcode back to a molecule |
| 3 | `03_the_screen.ipynb` | Simulating affinity selection and why the control sample matters |
| 4 | `04_sequencing_and_counts.ipynb` | Turning surviving barcodes into noisy sequencing counts |
| 5 | `05_finding_the_hits.ipynb` | Enrichment over control, ranking, and spotting real binders |
| 6 | `06_from_hit_to_real_compound.ipynb` | On-DNA vs off-DNA, confirmation assays, and honest limitations |
| 7 | `07_del_meets_machine_learning.ipynb` | Training a model on DEL data to screen far larger libraries |

A note on the data: the chemistry in these notebooks is real, but every binding
strength, sequencing count, and hit call is simulated so the pipeline is fully
reproducible without a lab. Simulated values are labelled as such wherever they
appear.

## References

- Brenner, S. & Lerner, R. A. (1992). Encoded combinatorial chemistry. *PNAS* 89, 5381-5383.
- Clark, M. A. et al. (2009). Design, synthesis and selection of DNA-encoded small-molecule libraries. *Nat. Chem. Biol.* 5, 647-654.
- Satz, A. L. et al. (2022). DNA-encoded chemical libraries. *Nat. Rev. Methods Primers* 2, 3.
- Open DEL + ML pipeline finding selective WDR91 binders (Kd 2.7-21 uM) by screening ~37 billion Enamine REAL molecules. *J. Med. Chem.* (2025). DOI: 10.1021/acs.jmedchem.5c01972
- CK1a/d DEL-ML study: ~10% overall confirmed hit rate across 15 DEL+ML combinations; HitGen's DEL gave the best per-library rate (15%) and ChemProp the best per-model rate (16%). *npj Drug Discovery* (2025). DOI: 10.1038/s44386-025-00007-4 - https://www.nature.com/articles/s44386-025-00007-4
- BELKA dataset (Leash Bio; ~100M molecules; BRD4, sEH, HSA). https://polarishub.io/datasets/leash-bio/belka-v1
- KinDEL dataset (insitro; 81M molecules; MAPK14, DDR1; with held-out Kd). https://github.com/insitro/kindel - paper: https://arxiv.org/abs/2410.08938
- HitGen OpenDEL CK1a/d raw counts and refactored pipeline. https://github.com/broadinstitute/DEL-ML-Refactor
