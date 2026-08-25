# eden

**eDNA Depth-invariant Encoder Normalization**

EDEN is a deep generative normalization method for environmental DNA (eDNA)
metabarcoding count data. It replaces rarefaction with a variational
autoencoder that learns a depth-invariant representation of each community
while using all sequencing reads, so no data is thrown away.

---

## What is EDEN?

Metabarcoding produces count tables in which samples are sequenced to very
different depths. The usual fix, rarefaction, discards reads to make every
sample the same depth, which throws away real data. EDEN takes a different
approach. It learns a normalized, depth-invariant representation of each
sample with a variational autoencoder that uses a zero-inflated negative
binomial likelihood, a model built for the overdispersion and excess zeros
that are typical of eDNA data.

EDEN has an optional phylogenetic extension called **EDEN-P**. It shares
dispersion information between closely related taxa, which improves
estimates for rare species. EDEN-P is switched on only when a Pagel's
lambda test finds significant phylogenetic signal, so the phylogenetic
model is never forced on data that does not support it.

## Why use it?

- **Uses all your data.** No reads are discarded to reach a common depth.
- **Built for eDNA.** Zero-inflation and overdispersion are modelled directly.
- **Reports uncertainty.** Every sample gets a posterior uncertainty, which
  rarefaction, CLR, CSS, and DESeq2 do not provide.
- **Phylogenetics only when justified.** EDEN-P is applied only when a
  signal test supports it, and improves rare-taxon estimates when it is used.
- **Works with phyloseq.** Returns a normalized phyloseq object that plugs
  into every downstream beta-diversity method.
- **Self-contained.** The Python backend installs itself. No manual conda
  or PyTorch setup is needed.

## Installation

```r
# install.packages("remotes")
# install.packages("BiocManager")
BiocManager::install(c("phyloseq", "basilisk"))
remotes::install_github("SkInjamamulIslam/eden")
```

The first call to `eden_normalize()` builds a private Python environment
automatically. This is a one-time download, and no further setup is required.

## Windows users: important first-time setup

On Windows, the automatic Python setup (via basilisk) cannot install into a
folder whose path contains a space. If your Windows username has a space in
it (for example `C:\Users\Sk Injamamul Islam\`), the first run will fail with an
error like:

> 'Destination Folder' contains spaces. This can cause problems with several
> conda packages. Please remove the spaces from the destination folder.

To avoid this, point the Python environment to a folder with no spaces in
its path **before** you load the package, in a fresh R session:

```r
Sys.setenv(BASILISK_EXTERNAL_DIR = "C:/basilisk")
library(eden)
```

To make this permanent so you never repeat it, add the same line to your
`.Rprofile`:

```r
cat('Sys.setenv(BASILISK_EXTERNAL_DIR = "C:/basilisk")\n',
    file = "~/.Rprofile", append = TRUE)
```

Then restart R. macOS and Linux users are not affected.

## Usage

EDEN accepts several input formats. All of them return the same kind of
result, and all of them accept the same optional arguments (such as `model`
and `batch`).

From QIIME2 artifacts:

```r
library(eden)

res <- eden_normalize(
  table_qza    = "table.qza",
  tree_qza     = "rooted-tree.qza",   # optional, enables EDEN-P
  taxonomy_qza = "taxonomy.qza",      # optional
  metadata     = "metadata.tsv"       # optional
)

res   # prints a summary: model used, Pagel lambda, and the outputs
```

From a phyloseq object:

```r
res <- eden_from_phyloseq(ps)
```

From a plain count table (CSV or TSV) or a matrix:

```r
res <- eden_from_table("counts.csv", tree = "tree.nwk", metadata = "meta.csv")
res <- eden_from_matrix(count_matrix, tree = phylo_object)
```

### Optional arguments

These work on every input function above. You can use them alone or together.

**`model`** chooses the model. The default is `"auto"`, which lets EDEN
decide (see Model selection below). You can force a choice instead:

```r
res <- eden_from_phyloseq(ps, model = "auto")     # default: EDEN decides
res <- eden_from_phyloseq(ps, model = "EDEN")     # force base model
res <- eden_from_phyloseq(ps, model = "EDEN-P")   # force phylogenetic model
```

**`batch`** sets the training mini-batch size. The default is 32, which
suits the small sample sizes typical of eDNA studies, and most users never
need to change it. Set a smaller value only if you have a very large dataset
or limited memory:

```r
res <- eden_from_phyloseq(ps, batch = 16)
res <- eden_normalize(table_qza = "table.qza", batch = 16)
```

The batch size is capped at the number of samples automatically, so setting
it larger than your dataset does no harm.

You can combine arguments freely:

```r
res <- eden_from_phyloseq(ps, model = "EDEN-P", batch = 16)
```

## Outputs: you choose the representation

Every run returns three things, and you pick the one that fits your analysis.

```r
# 1. Reconstructed-count phyloseq object.
#    A drop-in replacement for a rarefied table. Works with every
#    phyloseq and vegan beta-diversity method.
phyloseq::distance(res$phyloseq, "bray")
phyloseq::ordinate(res$phyloseq, "PCoA", "bray")

# 2. Depth-invariant latent embedding (use Euclidean distance).
dist(res$latent, "euclidean")

# 3. Per-sample posterior uncertainty.
res$uncertainty
```

You can add taxonomy to a result at any time:

```r
res <- eden_add_taxonomy(res, taxonomy_qza = "taxonomy.qza")
```

### Which output should I use?

The two main outputs are not interchangeable. Choose based on your goal:

- **`res$phyloseq` (reconstructed counts)** behaves like a standard
  normalized count table. Use it for a familiar workflow with Bray-Curtis,
  UniFrac, and similar methods.
- **`res$latent` (depth-invariant embedding)** carries EDEN's
  depth-invariant representation, and this is where EDEN-P's phylogenetically
  informed structure appears. Use it with Euclidean distance.

## Model selection

With `model = "auto"` (the default), EDEN runs a Pagel's lambda test on
per-taxon dispersion. EDEN-P is chosen only when lambda is above 0.30 and
p is below 0.05. Otherwise plain EDEN is used. You can force either model
with `model = "EDEN"` or `model = "EDEN-P"`.


## Notes

- Weighted UniFrac on the EDEN-P output applies the phylogeny a second time,
  since EDEN-P has already used it. Interpret those results with that in mind.
- Downstream taxonomic aggregation works on EDEN's reconstructed (modelled)
  counts, not on the raw observed reads.

## Citation

If you use EDEN, please cite [manuscript in preparation].

## License

MIT
