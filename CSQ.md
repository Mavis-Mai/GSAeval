# CSQ algorithm versions and validation

The CSQ tools compare annotated coding structures across species. A low score can reflect genuine evolutionary divergence, an incorrect homolog or a gene model error. Single-CDS models have no coding junctions to compare. The default five fitted component weights and the plant and animal grading thresholds are unchanged.

## Running CSQ

```bash
python GSAeval csq2batch -f genome.fa -g genes.gff3 -w plant -m panel.tsv -o batch --reuse
python GSAeval csq2sp -f genome.fa -g genes.gff3 -F ref.fa -G ref.gtf -w plant --algorithm-version 2.0 --homology candidates -k 5
python GSAeval csq2ref -f genome.fa -g genes.gff3 -b monocot --max-target-seqs 5 --algorithm-version 2.0
```

The tab-separated panel has a header with `species` and either `lib` or both `fasta` and `gtf`. An optional `genepairs` column supplies two-column transcript pairs. Paths are relative to the manifest. Use unique species names, including after filename normalization. Use separate output directories for independent experiments.

| --algorithm-version | Input and scoring |
| --- | --- |
| legacy | Reproduce historical GFF conversion with gffread, reading-frame handling, directional matching and placeholder splice sites. Existing unversioned pair tables are treated as legacy only during explicit replay. |
| 1.1 (default) | Direct GFF3/GTF parsing, strand-aware phase propagation and translation, symmetric CDS matching with one best path per cost matrix. Preserves the historical intron-site component. |
| 1.2 | Evaluate up to three distinct minimum-cost paths for each of the phase and length matrices. Score real donor and acceptor boundaries using twice the larger intron count as denominator. Terminal placeholders and ambiguous bases cannot contribute matches. |
| 2.0 | Use 1.2 scores and add protein-aligned boundary evidence. The default homolog search uses five candidates. CSQ2ref also reports family-first labels. |

The version option also applies to `build`, `calculate` and `script/builddatabase_one_step.py`. Versions 1.2 and 2.0 report `Legacy_CSQ` and `Legacy_Intron_site_score` on the same input records. A complete historical comparison also requires the corresponding historical libraries and homolog pairs.

### Libraries and homolog selection

The first CDS in transcription order supplies the reading frame. Missing or invalid initial phase falls back to zero and is flagged. Subsequent phases use `(previous_phase - previous_length) % 3`. Translation skips initial phase bases once and ignores incomplete terminal codons. The optional exon mode retains the coding sequence translation separately. Generated libraries keep the five-column format. Keep the adjacent `.models.tsv` with each library for locus IDs, coordinates, phase diagnostics and exon-mode translation. Prebuilt libraries alone cannot establish the original strand extraction, correct gene grouping or reconstruct missing coding coordinates.

By default CSQ2sp uses reciprocal best hits and CSQ2batch uses a forward hit in legacy through 1.2. Override with `--homology forward|reciprocal|candidates` and `-k`. DIAMOND reports up to k transcripts. Ranking uses bit score, coverage, E-value and ID. Candidate mode prefers a distinct reference gene whose best reverse hit is the query, with forward rank as fallback. It keeps a transcript-level fallback where gene IDs are unavailable. Isoforms can occupy multiple slots before deduplication. Ambiguity describes tied top bit scores among reported distinct hits. Inspect `*.homology.tsv` for selection, reciprocal evidence and coverage. Structural scores are computed after automatic selection. Manual pairs bypass DIAMOND. Modern batch grading keeps the first scored manual pair per query per species.

CSQ2ref assigns the best sequence hit to a BUSCO family and member. With `-l` it scores supplied BUSCO assignments against family members. The traditional Good threshold is the lower of 0.90 and the family cutoff. Version 2.0 adds `Family_label` using the available family cutoff, with a 0.90 fallback. Build custom BUSCO libraries with one genome directory per species. Match each BUSCO table stem to its genome directory if transcript IDs are shared.

### Batch interpretation

* `coverage.tsv` and `transcript_status.tsv` distinguish Single_CDS, Invalid_structure, No_hit, Unmapped_ID, Insufficient_evidence and Scored for newly built modern targets. With_CSQ includes scored loci with insufficient support. Transcript counts are separate from mapped loci. Invalid_structure includes loci without usable CDS features.
* `gene_assessment.tsv` lists evidence by transcript. `gene_locus_classify.tsv` counts each mapped gene once. Any Good transcript makes a locus Good. Check requires all assessed transcripts to be Check. Mixed Check and NA gives NA. The locus Q3 is the largest Q3 among transcripts with its final label. An unassessed locus retains the historical Missing homologous genes label. Use Status to distinguish causes.
* `Rule_A` is the primary label. At least two species scoring 0.98 or higher give Good. Otherwise a missing fraction of at least 0.60 gives NA. The remaining cases require Q3 strictly above 0.90 for plants or 0.95 for animals to be Good. `Rule_B` omits automatic promotion. `Rule_C` requires two distinct genera for promotion. `Rule_D` uses weighted missingness and Q3 without automatic promotion. These columns are sensitivity checks.
* For D, provide an independent tree with `--species-tree tree.nwk`. Each branch contributes its length divided by its sampled descendant count to each descendant tip. All references must be present with nonnegative branch lengths and positive total tip weights. Without a tree, each genus has unit total weight. Genus is the first space- or underscore-delimited token. Q3 interpolates between weighted rank centers, and effective support is the squared weight sum divided by the sum of squared weights over observed species. See `species_weights.tsv`.
* Conserved-gene NJ trees are used only for the Near/Far diagnostic. If no tree can be built, or one group lacks observations, phylogenetic status is NA. Grading still runs.
* `--reuse` checks SHA-256 fingerprints of inputs, generated artifacts, configuration and the DIAMOND binary for automatic searches. Metadata is published last and missing metadata triggers recomputation. Increase CACHE_VERSION when changing the algorithm or the file format. To grade existing pairs explicitly, add `--pairwise-input /path/to/pairwise --algorithm-version legacy` for unversioned results. Each species directory must contain `output.csq.tsv`. Replay checks the score schema, version and target IDs. It skips library building, NJ inference, detailed coverage and site aggregation. The caller must verify historical sample and reference provenance.

### Experimental boundary diagnostics

In 2.0, `*.sites.tsv` reports transcript-oriented CDS numbers, coordinates when available, coding offsets and codon phases. The alignment is global with match 2, mismatch −1, gap open −8 and extension −1. A boundary requires three ungapped residues on each side, at least three identities in that window and no X. Alignments over 25 million residue pairs are marked uncallable to limit memory. Exact matches take priority, followed by one-to-one shifts up to 30 nucleotides. Target_only and Reference_only describe observed differences without inferring gain or loss. Shift_nt is the reference offset minus the projected target offset.

Intron_position_score is twice the number of conserved introns divided by callable boundaries across both records. Callable_fraction includes both sides. Worst_local_score is zero if any callable event differs and one if all agree. Missing metrics indicate no callable evidence. Abnormal_fraction counts discordant events among callable events, with a shifted pair counted once. `intron_evidence.tsv` summarizes support and conflict by target boundary, counting each species once. Conflicting calls within a species are uncallable. These diagnostics do not change the five-component score.

## Regression and perturbation tests

```bash
python -m unittest discover -s other_scripts -p 'test*.py' -q
python other_scripts/benchmark_csq.py Dataset/v3_liliopsida_odb12_lib.txt --families 120 -o benchmark
```

The benchmark splits families by a deterministic hash. For each selected family it compares a reference member with a second member before and after controlled structural edits. The fifth percentile of clean calibration scores sets each metric's alert threshold. Test metrics include AUROC, recall, false-positive rate and paired wins. Results include component and leave-one-component-out comparisons. The controls are annotated homologs with possible natural differences. Simulated performance alone cannot establish accuracy on real annotation errors.
