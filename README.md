# CodonScope

Codon usage analysis, host compatibility and Monte Carlo codon optimisation for five reference
genomes (*E. coli*, *B. subtilis*, *S. cerevisiae*, *D. melanogaster*, *H. sapiens*). Real data only.

## Install
```
pip install -e ".[test]"          # numpy scipy pandas matplotlib pillow tabulate (+ pytest, biopython)
pytest                            # 23 tests
```

## Data (5 files)
For each species download from NCBI Datasets (genome page, green-check reference assembly, RefSeq,
*Genomic coding sequences (FASTA)* only) and keep `cds_from_genomic.fna`:

| Species | RefSeq assembly | Save as |
|---|---|---|
| *E. coli* K-12 | GCF_000005845.2 | `data/ecoli.fna` |
| *B. subtilis* 168 | GCF_000009045.1 | `data/bsub.fna` |
| *S. cerevisiae* | GCF_000146045.2 | `data/yeast.fna` |
| *D. melanogaster* | GCF_000001215.4 | `data/fly.fna` |
| *H. sapiens* | GCF_000001405.40 | `data/human.fna` |

Optional, for validation: a Kazusa codon usage table per species (https://www.kazusa.or.jp/codon/,
"Display codon usage table", save the text).

## Run
```
codonscope build "E. coli=data/ecoli.fna" "B. subtilis=data/bsub.fna" "S. cerevisiae=data/yeast.fna" \
                 "D. melanogaster=data/fly.fna" "H. sapiens=data/human.fna" --out profiles.npz
codonscope analyse --profiles profiles.npz --host "E. coli" --out results
```
`build` reads and cleans the FASTA files once (the human file takes the longest) and caches them.
`analyse` writes, in `results/`: `SUMMARY.md`, `results.json`, `table_iv.tex` (rows for the report),
`designs.fasta`, `annealing.gif`, `tables/*.csv` (per-gene tables, RSCU with bootstrap intervals,
chi-square, host matrix, transfer benchmark and genome scan, objective-weight grid, optimiser comparison
and trace, convergence) and `figures/*.png` (RSCU heatmap, Nc vs GC3 with Wright's curve, PCA, dendrogram,
Boltzmann fit, host matrix, transfer benchmark, annealing trace, convergence, optimiser comparison).
Useful options: `--boot 50` (faster), `--steps 5000`, `--no-animation`, `--no-tune`,
`--kazusa "E. coli=data/kazusa_ecoli.txt" ...`, `--cds my_gene.fna` (improve an existing CDS),
`--protein-file protein.faa`.

Other commands
```
codonscope profile data/ecoli.fna                              # one genome: GC3, Nc, rejected records
codonscope rank my_gene.fna --profiles profiles.npz            # rank the five hosts for one CDS
codonscope scan --profiles profiles.npz --host "H. sapiens" --out flagged.csv   # genes with foreign usage
codonscope optimise --profiles profiles.npz --host "E. coli" --cds my_gene.fna --out optimised.fasta
codonscope validate --profiles profiles.npz --kazusa "E. coli=data/kazusa_ecoli.txt"
```
`optimise` reports CAI, GC, GC3, repeated 10-mers and Nc for original / greedy / annealed designs.
Nc of a single short gene is only indicative.

## Notebook
`notebooks/CodonScope.ipynb` runs everything step by step with inline figures (dependencies declared in
its first cell; edit `DATA` if your files are elsewhere). `build_notebook.py` regenerates it.

## Code map
| File | Role |
|---|---|
| `code.py` | genetic code, 59 scored codons / 18 amino acids |
| `io.py` | FASTA reading, cleaning, codon counts |
| `species.py` | species datasets, profile cache (`build`) |
| `metrics.py` | RSCU, GC3, Nc, expected Nc, CAI |
| `compare.py` | chi-square, PCA, clustering |
| `boltzmann.py` | Boltzmann fit of codon choice (T_eff) |
| `optimiser.py` | simulated annealing, greedy baseline, objective-weight tuning |
| `hosts.py` | host ranking, host matrix, transfer benchmark and genome scan |
| `kazusa.py` | validation against Kazusa tables |
| `experiments.py` | bootstrap (codons within genes or genome), convergence, per-gene tables |
| `plots.py` | all figures and the annealing animation |
| `pipeline.py`, `cli.py` | orchestration and commands |

## Honest limits
* Verify the preproinsulin sequence in `optimiser.py` against UniProt P01308 (typed from memory).
* Reference genes are found by gene symbol (`rpl*`/`rps*`); check the count printed by `build`.
* The longest valid CDS per gene stands in for a canonical transcript.
* CAI is a proxy for expression; there is no wet-lab validation.
* The transfer screen threshold (z > 3) and the optimiser weights are heuristics; the weights are chosen
  from a grid by a stated rule (highest CAI with GC within 0.02 of the host and no repeated 10-mers).
* Tests use small hand-built inputs; the pipeline was exercised end to end on throw-away mock FASTA files,
  not on the five real genomes.
