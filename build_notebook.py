"""Builds notebooks/CodonScope.ipynb (run once; the notebook itself is the deliverable)."""
import nbformat as nbf
nb = nbf.v4.new_notebook()
M = lambda t: nbf.v4.new_markdown_cell(t)
C = lambda t: nbf.v4.new_code_cell(t)
nb.cells = [
M("# CodonScope: codon usage, host compatibility and codon optimisation\n\n"
  "Runs the whole project on the five RefSeq genomes. **Before running:** put the five `cds_from_genomic.fna` files in a `data/` folder "
  "(or edit `DATA` below), then choose *Run all*. Every cell uses real data only."),
C("# Dependencies (uncomment once). The codonscope package itself is imported from this project folder.\n"
  "# %pip install numpy scipy pandas matplotlib pillow tabulate scikit-learn biopython\n"
  "import os, sys, pathlib\n"
  "for p in ('.', '..'):\n"
  "    if (pathlib.Path(p) / 'codonscope').exists():\n"
  "        sys.path.insert(0, str(pathlib.Path(p).resolve()))\n"
  "import numpy as np, pandas as pd\n"
  "from IPython.display import Image, display\n"
  "from codonscope import (boltzmann, compare, experiments, hosts, kazusa, metrics, optimiser, pipeline, plots)\n"
  "from codonscope.species import from_fasta, get\n"
  "pd.set_option('display.precision', 3)"),
C("# ---- settings ----\n"
  "DATA = {  # name -> CDS FASTA (NCBI RefSeq cds_from_genomic.fna)\n"
  "    'E. coli': 'data/ecoli.fna', 'B. subtilis': 'data/bsub.fna', 'S. cerevisiae': 'data/yeast.fna',\n"
  "    'D. melanogaster': 'data/fly.fna', 'H. sapiens': 'data/human.fna'}\n"
  "HOST = 'E. coli'                      # host for the optimiser\n"
  "PROTEIN = optimiser.PREPROINSULIN     # verify against UniProt P01308 before reporting\n"
  "STEPS = int(os.environ.get('CODONSCOPE_STEPS', 20000))\n"
  "BOOT = int(os.environ.get('CODONSCOPE_BOOT', 100))\n"
  "KAZUSA = {}                           # e.g. {'E. coli': 'data/kazusa_ecoli.txt'} (saved from kazusa.or.jp/codon)\n"
  "OUT = pathlib.Path('notebook_figures'); OUT.mkdir(exist_ok=True)\n"
  "def show(path): display(Image(filename=str(path)))"),
M("## 1. Load and clean the genomes"),
C("species = [from_fasta(n, p) for n, p in DATA.items()]\n"
  "host = get(species, HOST)\n"
  "pd.DataFrame([{'species': s.name, 'genes kept': len(s.genes), 'ribosomal reference': int(s.ref.sum()), **s.rejected} for s in species]).fillna(0)"),
M("## 2. Per-species measures with bootstrap intervals (codons resampled within genes)"),
C("boots = {s.name: experiments.bootstrap_codons(s, BOOT) for s in species}\n"
  "rows = []\n"
  "for v in experiments.validation(species):\n"
  "    b = boots[v['species']]\n"
  "    rows.append({**v, 'GC3 95% CI': tuple(np.round(b['GC3_ci'], 3)), 'Nc 95% CI': tuple(np.round(b['Nc_ci'], 2)),\n"
  "                 'mean CAI': round(b['estimate']['mean_CAI'], 3), 'CAI 95% CI': tuple(np.round(b['mean_CAI_ci'], 3))})\n"
  "pd.DataFrame(rows)"),
C("gt = experiments.gene_table(host); gt.sort_values('CAI', ascending=False).head(10)  # per-gene table (host)"),
M("## 3. Effective number of codons against GC3, and RSCU"),
C("show(plots.nc_gc3(species, OUT / 'nc_gc3.png'))\nshow(plots.rscu_heatmap(species, OUT / 'rscu.png'))"),
M("## 4. Comparing species"),
C("chi = pd.DataFrame([dict(pair=f'{a.name} vs {b.name}', **dict(zip(('chi2','df','p','phi'), compare.chi_square(a.pooled, b.pooled))))\n"
  "                    for i, a in enumerate(species) for b in species[i+1:]]); display(chi)\n"
  "print('species-mean PC1 vs GC3, r =', round(compare.pc1_vs_gc3(species), 3), '(sign of a PC is arbitrary)')\n"
  "show(plots.pca_plot(species, OUT / 'pca.png')); show(plots.dendrogram_plot(species, OUT / 'dendro.png'))"),
C("# cross-check of our PCA against scikit-learn\n"
  "from sklearn.decomposition import PCA\n"
  "X = np.vstack([np.where(np.isnan(r), np.nanmean(r, 0), r) for r in (metrics.rscu(s.counts[s.long_enough()]) for s in species)])\n"
  "sk = PCA(2).fit(X).explained_variance_ratio_\n"
  "print('sklearn explained variance:', sk.round(4), ' ours:', compare.gene_pca(species)[2][:2].round(4))"),
M("## 5. Boltzmann model of codon choice"),
C("fits = [boltzmann.species_fit(s) for s in species]; display(pd.DataFrame(fits)); show(plots.boltzmann_plot(fits, OUT / 'boltz.png'))"),
M("## 6. Host compatibility and transfer screen"),
C("M_ = hosts.compatibility_matrix(species); names = [s.name for s in species]\n"
  "display(pd.DataFrame(M_, index=names, columns=names)); show(plots.compat_heatmap(M_, names, OUT / 'compat.png'))\n"
  "hgt = {f'{h.name}<-{d.name}': dict(zip(('recall','precision'), hosts.hgt_screen(h, d))) for h in species for d in species if h is not d}\n"
  "show(plots.hgt_plot(hgt, OUT / 'hgt.png'))"),
C("scan = hosts.scan_genome(host, species); print(int(scan.flagged.sum()), 'genes flagged in', host.name); scan.head(15)"),
M("## 7. Codon optimiser"),
C("grid = pd.DataFrame(optimiser.tune(PROTEIN, host.weights, host.gc, steps=min(STEPS, 10000)))\n"
  "pick = optimiser.choose(grid.to_dict('records')); display(grid); print('chosen:', pick)"),
C("seqs, rows_, trace = experiments.optimiser_comparison(host, PROTEIN, steps=STEPS, lam_gc=pick['lam_gc'], lam_rep=pick['lam_rep'])\n"
  "display(pd.DataFrame(rows_).T)\n"
  "show(plots.trace_plot(trace, host.gc, OUT / 'trace.png')); show(plots.optimiser_bars(rows_, host.gc, OUT / 'bars.png'))\n"
  "from Bio.Seq import Seq   # independent check that the protein is unchanged\n"
  "assert str(Seq(seqs['Annealed']).translate()) == PROTEIN; print('protein preserved; optimised CDS:\\n', seqs['Annealed'])"),
M("### Convergence over seeds, cooling length and final temperature"),
C("conv = experiments.convergence(host, PROTEIN, lam_gc=pick['lam_gc'], lam_rep=pick['lam_rep'])\n"
  "display(pd.DataFrame(conv)); show(plots.convergence_plot(conv, OUT / 'conv.png'))"),
M("### Annealing animation"),
C("gif = plots.animate_annealing(PROTEIN, host.weights, host.gc, OUT / 'annealing.gif', steps=min(STEPS, 12000),\n"
  "                              lam_gc=pick['lam_gc'], lam_rep=pick['lam_rep']); display(Image(filename=str(gif)))"),
M("## 8. Validation against Kazusa tables (optional)"),
C("if KAZUSA:\n"
  "    display(pd.DataFrame([kazusa.validate(get(species, n), open(p).read()) for n, p in KAZUSA.items()]))\n"
  "else:\n"
  "    print('Set KAZUSA = {name: table.txt} to run this step.')"),
M("## 9. Save every table, figure and the summary\n`results/SUMMARY.md` and `results/table_iv.tex` hold the numbers for the report."),
C("R = pipeline.run(species, 'results', host=HOST, protein=PROTEIN, steps=STEPS, boot=BOOT,\n"
  "                 kazusa_tables=KAZUSA or None)\nprint(open('results/SUMMARY.md').read()[:1500])"),
]
nbf.write(nb, 'notebooks/CodonScope.ipynb')
print('notebook written')
