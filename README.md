# DNA reference catalogue

A reproducible [Snakemake](https://snakemake.readthedocs.io) pipeline that builds a genomic reference catalogue for read-level taxonomic classification of environmental DNA (eDNA).

Each release gives users five things:

1. **Shards**: the reference sequences, split into bgzipped and indexed FASTA files that fit the alignment program's limits
2. **Genomes**: the same sequences, one bgzipped and indexed FASTA per genome, for any other use
3. **acc2taxid**: one table per source mapping every sequence to its NCBI taxID
4. **taxdump**: the exact NCBI taxonomy snapshot those taxIDs refer to
5. **Tables to look things up**: every genome with its taxID, lineage and NCBI statistics; every assembly NCBI offered, with why it is in the catalogue or not; and every sequence (see [Finding a genome](#finding-a-genome))

It replaces the manually built GeoGenetics catalogue v3 (`holi_db_wgs`, 2025-05-30) and is rebuilt for every release, with each build fully documented and validated.

## Sources

Each source becomes a separate **sub-catalogue** with its own shards, genomes, acc2taxid and tables, so users can align against one source, several, or all of them. All sources share one NCBI taxonomy, so any combination gives consistent assignments.

| Source | Type | Contents | Status |
|---|---|---|---|
| `wgs_eukaryota` | `ncbi_genomes` | NCBI genome assemblies (RefSeq and GenBank) of eukaryotes, filtered as in v3, one per species | built and validated |
| `wgs_bacteria` | `ncbi_genomes` | NCBI genome assemblies of bacteria, filtered on NCBI's CheckM estimates (≥ 90% complete, ≤ 5% contamination), one per species | built and validated (test builds) |
| `wgs_archaea` | `ncbi_genomes` | as bacteria, for archaea | built and validated (test builds) |
| `core_nt` | `blast_db` | NCBI's BLAST nucleotide database, exactly as in v3: sequences of Eukaryota and of "other entries" (vectors, synthetic constructs, environmental sequences), ≥ 20 bp, identical sequences of one taxon kept once, no PDB entries, only for taxa **without** a genome in `wgs_eukaryota` (exact taxID match), and never a sequence that is part of a `wgs_eukaryota` genome (by GenBank or RefSeq accession, from the genomes' sequence reports: a genome's mitochondrion or plastid record is often in core_nt too, under another taxID such as its subspecies). Adds the genes and barcodes of organisms known only from them. | built and validated (test builds) |
| `wgs_viruses` | `ncbi_genomes` | NCBI genome assemblies of viruses (an assembly holds all segments of a segmented virus): complete genomes only, one per species, RefSeq preferred; minimum sequence length 100 bp. About 35,000 species, incl. ~17,000 tailed phages. | built and validated (test builds) |
| `phylonorway` | `fasta_archive` | PhyloNorway plant genome skims, one assembly per sample, with an acc2taxid of NCBI taxIDs; a newer assembly (May 2026, ~206 million sequences) than v3's, **not decontaminated** (v3's was); minimum 200 bp as in v3 | new, first test pending |

v3's RefSeq mitochondrion and plastid sets are deliberately not included. A source type defines how a source's stage 1 works (what is downloaded and filtered); everything after it is shared by all sources.

**`fasta_archive` sources** (PhyloNorway) come as a tar.gz of FASTA files, often split into parts, plus an acc2taxid. Stage 1 checks the archive's MD5, unpacks it once into the cache (one FASTA per sample, a new archive version gets a new folder), and gives every sequence its taxID: optional corrections (`taxid_fixes`, as v3's `phylo_norway.fix.tsv`), merged taxIDs replaced by the current ones, and sequences without a taxID in the build's taxonomy removed (the first stage-2 step, `exclude_ids`, so every removal is reported); `metadata/<source>.taxid_changes.tsv` lists every change. Their file paths in `config.yaml` are relative to `catalogue.input_dir`, set in `workflow/config/local.yaml`.

## Pipeline

The pipeline has two stages. **Stage 1** is specific to a source type: it decides, before downloading sequences, which genomes or sequences go in. **Stage 2** and everything after it is the same for every source. The table shows the steps for NCBI genome sources; for `core_nt`, stage 1 is: update the BLAST database, list the sequences of the wanted taxa, filter as in v3, and group the sequences into chunks of 500,000 that go through stage 2 like genomes. The chunks' sequences are extracted by reading each of the database's volumes straight through, all volumes in parallel (one-by-one lookups took more than 24 h per chunk on network storage).

| Step | What happens | Main outputs (`<data_dir>/builds/<version>/`) |
|---|---|---|
| 1. Metadata | Download assembly metadata from NCBI Datasets (no sequences) | `metadata/<source>.metadata_raw.jsonl.gz` |
| 2. Metadata filters | Filter assemblies **before download**: eukaryotes as in v3 (status, notes, hybrids, N50, coverage, contigs, gaps); prokaryotes on NCBI's CheckM completeness and contamination; for every source, the taxID must be in the build's taxonomy snapshot | `metadata/<source>.metadata_filters.*` |
| 3. Best per species | Keep one assembly per species, preferring RefSeq | `metadata/<source>.best_per_species.tsv`, `species_lost.tsv` |
| 4. Selection | Final genome list (optionally a small random subset for testing) | `metadata/<source>.selected.tsv` |
| 5. Sequence filters | Download genomes (into the shared cache), then apply a configurable chain of filters (remove gap characters, minimum length 1 kb) and report every change; both in batches of genomes. A final check rejects a genome with nothing left and, if configured (`genome_check: long_contigs:`), one with too small a fraction of its bases in contigs of at least L bp | `metadata/<source>.sequence_filters.*` |
| 6. Shards | Shuffle all sequences (fixed seed) into shards below size and sequence-count limits | `metadata/<source>.shards.*`, `work/<source>/shards/<source>.<n>.fas.gz` |
| 7. Annotation | acc2taxid, a per-sequence table (molecule type, organelles, original headers), and the genome tables users search | `taxonomy/ncbi/<source>.acc2taxid.gz`, `metadata/<source>.sequences.tsv.gz`, `genomes.tsv`, `assemblies.tsv.gz` |
| 8. Release reports | Summary, tool and snapshot versions, release-wide validation | `release/summary.tsv`, `versions.tsv`, `validation.tsv` |
| 9. Publish | Copy the deliverables into a read-only release for users (run on purpose only) | `<releases>/<version>/` |

Every validation check runs and is written to `validation.tsv`, also when one fails; the end of the run then says either `Validation: all N checks PASS` or `VALIDATION FAILED` with the failed checks listed, and a build with a failed check cannot be published. The checks, per source:

| Check | What it guarantees |
|---|---|
| `shard_limits` | every shard is below 40 GB of FASTA and 16,777,215 sequences (DRAGEN's limit), recomputed from its index |
| `acc2taxid_match` | every sequence in the shards has a taxID, and every acc2taxid entry has a sequence |
| `taxids_known` | every taxID exists in the build's taxonomy |
| `counts_agree` | the shards hold exactly the sequences and bases left after the sequence filters |
| `unique_ids` | no sequence ID appears twice, across all sources |

Problems are caught as early as possible: for example, an assembly whose taxID is newer than the build's taxonomy snapshot is dropped by the metadata filters (`taxid_in_taxonomy`), before anything is downloaded.

### Sequence filters

- **Gap characters** (`-`, `.`, whitespace) are removed. NCBI genome FASTA contains none (checked: 0 changes in 1,000 genomes), so this is a safeguard. **Runs of N** (assembly gaps between contigs) are kept: removing them would join contigs into artificial sequence. Assemblies with many gaps are excluded earlier by the `gap_ratio` metadata filter.
- **Minimum length** 1,000 bp (100 bp for viruses, 20 bp for `core_nt`). In 1,000 eukaryote genomes this removed 8% of the sequences but only 0.005% of the bases.

### Batches of genomes

Downloads and sequence filters run in **batches of genomes** (`genome_batch_size` per source: 100 eukaryotes, 1,000 bacteria, 200 archaea, 2,000 viruses; one chunk for `core_nt`). One job downloads a batch (`download_batch`, on the machine running Snakemake, 8 at a time), and one job filters it (`filter_batch`, 8 genomes in parallel; a SLURM job with `dandy-slurm`). The first full build ran one job per genome and step: over 100,000 jobs, and Snakemake spent ~10 s per scheduling round on them, so it started only ~20 genomes an hour. With batches, a full build has a few hundred jobs.

Inside a batch, every genome still gets its own files and reports, written with the same commands as before (outputs checked identical). A genome is finished when its `genomes/<genome>.check.tsv` exists; a stopped or failed batch skips finished genomes when it runs again. One genome that fails fails only its batch, after the others in the batch are done.

Every setting in a source's config is checked when the run starts: a misspelled or misplaced setting stops the run instead of being ignored.

### Organelles and other molecules

Every sequence of a genome keeps the genome's taxID (in `core_nt`, every sequence has its own taxID). Its molecule type is taken from NCBI's sequence report (`nuclear` for eukaryotes, including linkage groups; `chromosome` for prokaryotes; `genome` for viruses; `mitochondrion`, `plastid`, or NCBI's own value such as `plasmid`). The reports are fetched in batches of genomes, one NCBI request per batch (`sequence_report_batch_size`, default 200); genomes NCBI returns no report for are listed in each batch's `missing.txt` and counted in `sequences.log.tsv`. A sequence is labelled as an organelle from its FASTA header only when NCBI has no label for it. Organelle sequences stay in the shards and are also listed in `metadata/<source>.organelles.tsv`.

## Quick start (local test)

Requirements: [Miniforge](https://github.com/conda-forge/miniforge) (conda/mamba) and Git.

```bash
git clone git@github.com:GeoGenetics/dna-reference-catalogue.git
cd dna-reference-catalogue

conda create -n snakemake -c conda-forge -c bioconda python=3.12 snakemake pytest
conda activate snakemake

pytest tests/ -q                                    # unit tests
snakemake --profile workflow/profiles/local -n      # dry run: show the plan
snakemake --profile workflow/profiles/local         # build the test catalogue
```

The local profile uses 4 cores, builds the tools' conda environments automatically (`workflow/envs/`), and allows at most 2 parallel NCBI downloads. With the default `config.yaml`, it builds a **test catalogue**: 12 random genomes and tiny shards, in about 6 minutes. The results are in `catalogue/builds/dev/`:

```bash
column -t -s $'\t' catalogue/builds/dev/release/summary.tsv
column -t -s $'\t' catalogue/builds/dev/release/validation.tsv
```

## Configuration

| File | Purpose | In Git |
|---|---|---|
| `config.yaml` | Sources, filters, shard limits, test subset | yes |
| `workflow/config/hpc.yaml` | Overrides for a full build (real shard limits, no subset) | yes |
| `workflow/config/local.yaml` | Machine-specific settings, e.g. `data_dir` and `input_dir` on the cluster. Read automatically if present. See `local.example.yaml` | **no** |
| `workflow/profiles/local/` | How Snakemake runs on a workstation (test subset) | yes |
| `workflow/profiles/dandy/` | Full builds on a dandy sandbox node (includes `hpc.yaml`) | yes |
| `workflow/profiles/dandy-slurm/` | Full builds with the jobs on dandy's SLURM cluster (account `caeg`); NCBI downloads and tiny steps stay on the node where Snakemake runs. Needs `snakemake-executor-plugin-slurm`. | yes |

Settings on the command line (`--config`, `--configfile`) override all of these.

### Builds and folders

- `catalogue.version` is the name of a build. It is `dev` while developing, so one folder is reused. For a release, give it a name, e.g. `2027-06`. The NCBI snapshot dates are recorded separately in `versions.tsv`.
- `catalogue.data_dir` is where everything the pipeline writes goes. The default, `catalogue`, is inside the repository folder (ignored by Git) for local tests; on the cluster, set it in `workflow/config/local.yaml`. All files of one build stay together:

```
<data_dir>/
├── builds/<version>/
│   ├── metadata/          NCBI metadata, filter reports, genome and sequence tables
│   ├── taxonomy/ncbi/     taxdump and <source>.acc2taxid.gz
│   ├── logs/
│   ├── release/           summary, versions, validation, config.used.yaml
│   └── work/<source>/     filtered genomes, shards
├── cache/
│   ├── ncbi_genomes/      raw NCBI genome downloads, shared by all builds
│   └── blast_db/core_nt/  the core_nt BLAST database (~300 GB), updated per build
└── releases/
    ├── <version>/         published release, read-only
    └── latest -> <version>
```

`update_blastdb.pl` fetches only what NCBI has changed in `core_nt` since the last build.

NCBI genomes are downloaded once into `cache/` and reused by every later build: an assembly `accession.version` never changes at NCBI (an update gets a new version), so a genome already in the cache is not downloaded again. A new release therefore downloads only genomes that are new or updated since the last one. The metadata and sequence reports are fetched fresh for every build. Genomes no build uses any more can be deleted from the cache at any time; they are simply downloaded again if needed.

## Running on dandy (KU)

Code lives in the repository on dandy; builds go to scratch (`data_dir` in `workflow/config/local.yaml`). Long runs go in `tmux`, so they continue when the connection drops.

```bash
tmux new -s catalogue                 # later: tmux attach -t catalogue; detach: control+b, d
conda activate snakemake
cd dna-reference-catalogue          # your clone on dandy

# on a sandbox node (64 cores, 8 NCBI connections)
snakemake --profile workflow/profiles/dandy --configfile <test.yaml> > run.log 2>&1

# or with the jobs on the SLURM cluster
snakemake --profile workflow/profiles/dandy-slurm --configfile <test.yaml> > run.log 2>&1
squeue -u $USER                       # in another terminal: the jobs in the queue
```

**Test builds** use a small config file passed with `--configfile` (it replaces the profile's `hpc.yaml`, so it repeats the shard limits):

```yaml
catalogue:
  version: test_sources           # a new name gives a fresh build folder
shards:
  max_fasta_gb: 40
  max_sequences: 16777215
subset:
  enabled: true
  n_genomes: 1000                 # per genome source, random but reproducible
  max_genome_size_mb: 1000000
  n_sequences: 100000             # core_nt: sequences kept
  seed: 12345
```

**Following a run:** `tail -3 run.log` shows the progress (`… of … steps`), and the end of the log says whether validation passed. To stop a run, press control+c **once** and wait: Snakemake then stops its jobs and removes their half-written files. A forced second control+c can leave truncated files that a restart takes as finished.

### Measured so far

| Build | Sources | Result | Time |
|---|---|---|---|
| test1000 | 1,000 eukaryotes (677 Gbp, 18 shards) | all checks PASS | 5 h 45 min at first; 2 h 43 min with the speed-ups below |
| test_sources2 | 1,000 eukaryotes, bacteria and archaea each (762,250 sequences) | 13/13 checks PASS | 2 h 48 min, mostly the bacteria metadata (> 1 million assemblies) |

Speed-ups that made the difference, all in the code and profiles:

- **8 NCBI connections** instead of 3–5: ~615 genomes per hour, against ~350.
- **bgzip level 1** for genomes and shards: shards about 2× faster, files ~9% larger.
- **Greedy scheduler with rule priorities**: with thousands of jobs ready, Snakemake's default scheduler itself was the bottleneck.
- **Batches of genomes** (see above): a full build has a few hundred jobs instead of over 100,000.
- **Genome cache**: a rebuild downloads only new or updated genomes.

For a full eukaryote build (~18,500 genomes, ~12 Tbp, ~300 shards), this projects to about 1.5 days of downloads plus several hours of shards on a sandbox node.

## Releases

```bash
# commit all code first: publishing refuses builds made from uncommitted code
snakemake --profile <profile> --configfile workflow/config/hpc.yaml \
    --config 'catalogue={"version": "2027-06"}'
snakemake --profile <profile> --configfile workflow/config/hpc.yaml \
    publish --config 'catalogue={"version": "2027-06"}'
```

`publish` refuses `dev`, builds with failed checks, builds from uncommitted code, and versions that already exist. A release is assembled in a hidden folder, made read-only, and only then renamed and linked as `latest`. On the same filesystem, shards and genomes are hard-linked rather than copied, so a release takes no extra space; keep the build's `work/` folder, since the release shares its files.

A release contains:

```
<releases>/<version>/
├── README.md                     version, snapshot dates, pipeline commit, per-source numbers
├── taxonomy/                     nodes.dmp, names.dmp, merged.dmp, delnodes.dmp, TAXDUMP_DATE
├── <source>/                     one self-contained sub-catalogue per source
│   ├── shards/                   <source>.<n>.fas.gz, .fai, .gzi  (for alignment)
│   ├── genomes/                  <accession>.fas.gz, .fai, .gzi  (same sequences, per genome)
│   ├── acc2taxid.gz
│   ├── genomes.tsv  assemblies.tsv.gz  sequences.tsv.gz
│   └── reference.yaml            entry for the classifier config (shards, acc2taxid, taxonomy)
├── versions.tsv  summary.tsv  validation.tsv  config.used.yaml
└── MANIFEST.sha256               check with: sha256sum -c MANIFEST.sha256
```

Each source is a sub-catalogue: align against one source, several, or all of them. All sources share one NCBI taxonomy, so any combination gives consistent taxonomic assignments.

Always use the taxdump shipped with a release together with its acc2taxid files, because NCBI merges and deletes taxIDs between taxonomy versions.

## Finding a genome

Two tables per NCBI genome source, with the same columns:

- `<source>/genomes.tsv`: the genomes **in the catalogue**, one per species
- `<source>/assemblies.tsv.gz`: **every** assembly NCBI offered for the source

Each row has the accession, organism, taxID, the species and its lineage (genus up to domain), the NCBI assembly details reported in v3 (BioProject, BioSample and its owner, assembly level, contig/scaffold N50 and L50, contigs, scaffolds, gaps, GC, coverage, organelles, total and ungapped length), and:

| Column | Meaning |
|---|---|
| `status` | `in_catalogue`, or why not: `removed_by_metadata_filter`, `not_best_for_species`, `removed_by_sequence_filters`, `not_in_subset` (test builds) |
| `status_detail` | the filter or check that removed it |
| `representative_accession` | the genome that represents this assembly's species in the catalogue (empty if the species has none) |
| `catalogue_sequences`, `catalogue_bp` | what of the genome is in the shards, after the sequence filters |
| `catalogue_mitochondrion`, `catalogue_plastid` | number of organelle sequences in the shards |
| `catalogue_shards` | the shards that hold its sequences |

Rows are sorted by species, so a species' catalogue genome comes first, followed by the assemblies that were not chosen. Examples:

```bash
# Is a species in the catalogue, and with which genome and taxID?
grep -i "ursus arctos" wgs_eukaryota/genomes.tsv | cut -f1,5,8,9,10

# Why is an assembly not in the catalogue?
zgrep GCA_000000000.1 wgs_eukaryota/assemblies.tsv.gz | cut -f1-4

# Which genome and shard does a sequence come from?
zgrep -w NC_012920.1 wgs_eukaryota/sequences.tsv.gz
```

The tables open directly in R (`readr::read_tsv`) or a spreadsheet. For `core_nt`, `sequences.tsv.gz` lists every sequence with its own taxID.

## Repository layout

```
Snakefile                 entry point: paths and rule files
config.yaml               main configuration
workflow/rules/           one .smk file per pipeline stage
workflow/envs/            pinned conda environments for the tools
workflow/profiles/        Snakemake profiles (how to run)
workflow/config/          configuration overrides
src/                      Python scripts called by the rules
  metadata_filters/       stage 1 filters per source type (ncbi.py, blast_db.py)
  fasta_archive/          stage 1 of fasta_archive sources: unpack.py, assign_taxids.py
  sequence_filters/       stage 2: run_batch.py (filters a batch of genomes), reports, checks
  batches.py              which genomes are in which batch
  shards/                 shard planning and writing
  annotation/             acc2taxid, sequence and genome tables
  release/                summary, validation, publish
tests/                    unit tests (pytest): pytest tests/ -q
```

## Status

- Built and validated locally (macOS, Apple Silicon) on the 12-genome test subset.
- On dandy (KU): test builds of 300 and 1,000 eukaryote genomes, and of three sources with 1,000 genomes each (`test_sources2`, all 13 checks PASS).
- `core_nt` and viruses: SLURM test build of all five sources (`test_slurm`, all 21 checks PASS).
- First full build started Dec 2026: stopped after a day, because one job per genome made Snakemake too slow (see "Batches of genomes"). Restarted with batches.

Next:

- the first full build of all sources;
- the first build with PhyloNorway, and its decontamination (in development, GeoGenetics/contam-bench);
- keep named hybrid species (e.g. *Fragaria x ananassa*) while still removing crosses (A x B)? to be decided;
- drift tests between releases, and a regression test against v3's selection;
- DRAGEN hash tables per shard.

## License

MIT, see [LICENSE](LICENSE).
