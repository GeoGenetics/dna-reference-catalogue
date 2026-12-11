# DNA reference catalogue

A reproducible [Snakemake](https://snakemake.readthedocs.io) pipeline that builds a genomic reference catalogue for read-level taxonomic classification of environmental DNA (eDNA).

Each release gives users five things:

1. **Shards**: the reference sequences, split into bgzipped and indexed FASTA files that fit the alignment program's limits
2. **Genomes**: the same sequences, one bgzipped and indexed FASTA per genome, for any other use
3. **acc2taxid**: one table per source mapping every sequence to its NCBI taxID
4. **taxdump**: the exact NCBI taxonomy snapshot those taxIDs refer to
5. **Tables to look things up**: every genome with its taxID, lineage and NCBI statistics; every assembly NCBI offered, with why it is in the catalogue or not; and every sequence (see [Finding a genome](#finding-a-genome))

Sources so far:

- whole-genome assemblies from NCBI (RefSeq and GenBank) of eukaryotes (`wgs_eukaryota`), bacteria (`wgs_bacteria`) and archaea (`wgs_archaea`), each with its own metadata filters: the v3 filters for eukaryotes, NCBI's CheckM completeness and contamination for prokaryotes;
- `core_nt`, NCBI's BLAST nucleotide database, built exactly as in v3: sequences of Eukaryota and of "other entries" (vectors, synthetic constructs, environmental sequences), at least 20 bp, identical sequences of one taxon kept once, PDB entries removed, and only for taxa **without** a genome in `wgs_eukaryota` (exact taxID match). It adds the genes and barcodes of organisms known only from them. Each source becomes a separate sub-catalogue with its own shards; all share one NCBI taxonomy. Further sources, including non-NCBI ones, are added as new source types.

## Pipeline

| Step | What happens | Main outputs (`<data_dir>/builds/<version>/`) |
|---|---|---|
| 1. Metadata | Download assembly metadata from NCBI Datasets (no sequences) | `metadata/<source>.metadata_raw.jsonl.gz` |
| 2. Metadata filters | Filter assemblies **before download**: eukaryotes as in v3 (status, notes, hybrids, N50, coverage, contigs, gaps); prokaryotes on NCBI's CheckM completeness and contamination; for every source, the taxID must be in the build's taxonomy snapshot | `metadata/<source>.metadata_filters.*` |
| 3. Best per species | Keep one assembly per species, preferring RefSeq | `metadata/<source>.best_per_species.tsv`, `species_lost.tsv` |
| 4. Selection | Final genome list (optionally a small random subset for testing) | `metadata/<source>.selected.tsv` |
| 5. Sequence filters | Download genomes, then apply a configurable chain of filters (remove gaps, minimum length) and report every change | `metadata/<source>.sequence_filters.*` |
| 6. Shards | Shuffle all sequences (fixed seed) into shards below size and sequence-count limits | `metadata/<source>.shards.*`, `work/<source>/shards/<source>.<n>.fas.gz` |
| 7. Annotation | acc2taxid, a per-sequence table (molecule type, organelles, original headers), and the genome tables users search | `taxonomy/ncbi/<source>.acc2taxid.gz`, `metadata/<source>.sequences.tsv.gz`, `genomes.tsv`, `assemblies.tsv.gz` |
| 8. Release reports | Summary, tool and snapshot versions, release-wide validation | `release/summary.tsv`, `versions.tsv`, `validation.tsv` |
| 9. Publish | Copy the deliverables into a read-only release for users (run on purpose only) | `<releases>/<version>/` |

Every validation check runs and is written to `validation.tsv`, also when one fails; the end of the run then says `VALIDATION FAILED` and lists the failed checks, and such a build cannot be published. The checks cover unique sequence IDs, acc2taxid matching the shards, all taxIDs present in the taxonomy, shard limits, and sequence and bp counts agreeing between steps.

### Organelles and other molecules

Every sequence keeps its genome's taxID. Its molecule type is taken from NCBI's sequence report (`nuclear` for eukaryotes, including linkage groups; `chromosome` for prokaryotes; `mitochondrion`, `plastid`, or NCBI's own value such as `plasmid`). The reports are fetched in batches of genomes, one NCBI request per batch (`sequence_report_batch_size`, default 200); genomes NCBI returns no report for are listed in each batch's `missing.txt` and counted in `sequences.log.tsv`. A sequence is labelled as an organelle from its FASTA header only when NCBI has no label for it. Organelle sequences stay in the shards and are also listed in `metadata/<source>.organelles.tsv`.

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
| `workflow/config/local.yaml` | Machine-specific settings, e.g. `data_dir` on the cluster. Read automatically if present. See `local.example.yaml` | **no** |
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
├── cache/ncbi_genomes/    raw NCBI downloads, shared by all builds
└── releases/
    ├── <version>/         published release, read-only
    └── latest -> <version>
```

NCBI genomes are downloaded once into `cache/` and reused by every later build: an assembly `accession.version` never changes at NCBI (an update gets a new version), so a genome already in the cache is not downloaded again. A new release therefore downloads only genomes that are new or updated since the last one. The metadata and sequence reports are fetched fresh for every build. Genomes no build uses any more can be deleted from the cache at any time; they are simply downloaded again if needed.

## Releases

```bash
# commit all code first: publishing refuses builds made from uncommitted code
snakemake --profile <profile> --configfile workflow/config/hpc.yaml \
    --config 'catalogue={"version": "2027-06"}'
snakemake --profile <profile> --configfile workflow/config/hpc.yaml \
    publish --config 'catalogue={"version": "2027-06"}'
```

`publish` refuses `dev`, builds with failed checks, builds from uncommitted code, and versions that already exist. A release is assembled in a hidden folder, made read-only, and only then renamed and linked as `latest`. On the same filesystem, the shards are hard-linked rather than copied.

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

Two tables per NCBI source, with the same columns:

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

The tables open directly in R (`readr::read_tsv`) or a spreadsheet.

## Repository layout

```
Snakefile                 entry point: paths and rule files
config.yaml               main configuration
workflow/rules/           one .smk file per pipeline stage
workflow/envs/            pinned conda environments for the tools
workflow/profiles/        Snakemake profiles (how to run)
workflow/config/          configuration overrides
src/                      Python scripts called by the rules
tests/                    unit tests (pytest)
```

## Status

- Built and validated end-to-end locally (macOS, Apple Silicon) on the test subset.
- Built and validated on dandy (KU) with test subsets of 300 and 1,000 genomes (`workflow/profiles/dandy`); a full-scale build is next.

## License

MIT, see [LICENSE](LICENSE).
