# Galah benchmarking

Pipeline: `scripts/benchmarking.smk` (Snakemake); figures: `scripts/benchmarking.qmd` (output in `figures/`).
Tools compared: galah v0.6.2 (also v0.5.0 and v0.6.1 in the pipeline), [skDER](https://github.com/raufs/skDER) (greedy clustering with skani), [gemsparcl](https://doi.org/10.64898/2025.12.30.695181) (MinHash ANI and nearest-neighbour graph clustering), [dRep](https://drep.readthedocs.io/) (using skani) and [pyani](https://github.com/widdowquinn/pyani) (ANIm).

## Standard benchmark

[Galah](https://github.com/wwood/galah) was benchmarked against skDER, gemsparcl, dRep and pyani at 100, 500, 1,000, 5,000, 10,000 and 50,000 genomes, using 32 CPUs, 250GB memory, and a 48-hour walltime limit.

![Benchmarking of galah against skDER, dRep, pyani and gemsparcl across genome catalogue sizes](figures/benchmarking_summary_figure_lines.png)
**Figure S1: Dereplication benchmarking.** We benchmarked galah with defaults and galah in “low memory” mode against skDER, gemsparcl, dRep and pyani at 100, 500, 1,000, 5,000, 10,000 and 50,000 genomes, with 5 independent genome samplings, using 32 CPUs, 250GB memory, and a 48-hour walltime limit. Points represent mean ± standard error of (a) total walltime, (b) CPU time, and (c) peak memory for each process. Jobs that exceeded either total RAM or walltime are not shown.

Only galah, gemsparcl and skDER completed the full range within 48 hours.
At 50,000 genomes, galah was faster (0.6 min, 15-16 GB) than both skDER (1.3-1.8 min, 47-50 GB) and gemsparcl (0.9 min, 0.4-0.5 GB), while gemsparcl used substantially less memory than either.
dRep became progressively slower and more memory-hungry (42-45 min and 10-13 GB at 10,000 genomes) and did not complete within 48 hours at 50,000 genomes, while pyani exhausted memory at 5,000 genomes and above.
galah's low-memory mode did not pay off at this scale: at 50,000 genomes it had both higher peak memory (18-19 GB) than galah's default mode and a longer runtime (6.7-6.9 min), suggesting any benefit would only emerge at genome counts beyond those tested here.

## Clustering against a reference catalogue

Growing a genome catalogue over time usually means re-dereplicating everything from scratch against the new batch of genomes.
Galah's `--reference-genomes` option instead lets new genomes be clustered directly against an already-dereplicated reference set: the new genomes are first dereplicated amongst themselves (so they don't need to be pre-dereplicated by the caller), and only the resulting representative(s) are then compared against the reference set - reference-vs-reference comparisons are never made, so only a small number of input-vs-reference comparisons are needed, rather than all-vs-all.

We benchmarked this by clustering 100 to 50,000 input genomes against all 346,233 genomes in [GlobDB](https://globdb.org/) r232 as reference genomes, comparing galah's low-memory mode (clustering the input genomes together with all reference genomes) against galah's `--reference-genomes` mode (clustering the new genomes against the pre-existing reference set) and gemsparcl.

![Benchmarking galah low-memory mode against galah --reference-genomes mode and gemsparcl with 346,233 GlobDB r232 reference genomes](figures/benchmarking_summary_figure_lines_globdb.png)
**Figure S2: Reference genome benchmarking.** We benchmarked galah with defaults, galah in “low memory” mode, and galah in “reference genome” mode against skDER, gemsparcl, dRep and pyani at 100, 500, 1,000, 5,000, 10,000 and 50,000 genomes against 346,233 reference genomes, with 5 independent genome samplings, using 32 CPUs, 250GB memory, and a 48-hour walltime limit. Tools without a reference genome mode were given the genomes as a single package. Points represent mean ± standard error of (a) total walltime, (b) CPU time, and (c) peak memory for each process. Jobs that exceeded either total RAM or walltime are not shown.

Only gemsparcl, galah in low-memory mode and galah in `--reference-genomes` mode completed the analysis; dRep exceeded the walltime limit, while skDER and galah's default mode exhausted available memory.
galah's `--reference-genomes` mode was the fastest (11-13 min and 89-93 GB at 50,000 input genomes), but gemsparcl required the least memory (16 min and 1.3-4.8 GB at 50,000 input genomes).
`--reference-genomes` mode was also substantially faster and required considerably less memory than galah's low-memory mode (161-167 min and 155-156 GB at 50,000 input genomes), because it greatly reduces the number of pairwise comparisons required.

## Comparison of clusters formed

Cluster counts were fairly stable across tools in both benchmarks, with the exception of pyani, which uses a different clustering method and reported more clusters on average than the other tools (2% more, normalised by the mean across tools).

![Normalised cluster counts relative to the mean across tools](figures/benchmarking_clusters_summary_figure.png)
**Figure S3: Cluster formation in benchmarks.** Normalised cluster count (calculated as the proportional difference from the mean across all tools for a given replicate) for (a) the basic dereplication benchmark and (b) the reference genome dereplication benchmark. Points represent mean ± standard error. In (a), galah, galah (low memory), skDER, dRep and gemsparcl agree to within a fraction of a percent. In (b), galah (low memory), galah (reference genomes) and gemsparcl are also highly consistent.
