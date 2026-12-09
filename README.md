# DNA reference catalogue

A reproducible [Snakemake](https://snakemake.readthedocs.io) pipeline that builds a genomic reference catalogue for read-level taxonomic classification of environmental DNA (eDNA).

Each release gives users three things:

1. **Shards**: the reference sequences, split into bgzipped and indexed FASTA files that fit the alignment program's limits
2. **acc2taxid**: one table per source mapping every sequence to its NCBI taxID
3. **taxdump**: the exact NCBI taxonomy snapshot those taxIDs refer to

The first source is eukaryotic whole-genome assemblies from NCBI (RefSeq and GenBank). The pipeline is built so that further sources, including non-NCBI ones, can be added as new source types.

## Pipeline

| Step | What happens | Main outputs (`<output_dir>/<version>/`) |
|---|---|---|
| 1. Metadata | Download assembly metadata from NCBI Datasets (no sequences) | `metadata/<source>.metadata_raw.jsonl.gz` |
| 2. Metadata filters | Filter assemblies **before download** (status, notes, hybrids, N50, coverage, contigs, gaps) | `metadata/<source>.metadata_filters.*` |
| 3. Best per species | Keep one assembly per species, preferring RefSeq | `metadata/<source>.best_per_species.tsv`, `species_lost.tsv` |
| 4. Selection | Final genome list (optionally a small random subset for testing) | `metadata/<source>.selected.tsv` |
| 5. Sequence filters | Download genomes, then apply a configurable chain of filters (remove gaps, minimum length) and report every change | `metadata/<source>.sequence_filters.*` |
| 6. Shards | Shuffle all sequences (fixed seed) into shards below size and sequence-count limits | `metadata/<source>.shards.*`; shards in the data folder: `<source>/shards/<source>.<n>.fas.gz` |
| 7. Annotation | acc2taxid and a per-sequence table (molecule type, organelles, original headers) | `taxonomy/ncbi/<source>.acc2taxid.gz`, `metadata/<source>.sequences.tsv.gz` |
| 8. Release reports | Summary, tool and snapshot versions, release-wide validation | `release/summary.tsv`, `versions.tsv`, `validation.tsv` |
| 9. Publish | Copy the deliverables into a read-only release for users (run on purpose only) | `<releases>/<version>/` |

The build fails if any validation check fails. The checks cover unique sequence IDs, acc2taxid matching the shards, all taxIDs present in the taxonomy, shard limits, and sequence and bp counts agreeing between steps.

### Organelles and other molecules

Every sequence keeps its genome's taxID. Its molecule type is taken from NCBI's sequence report (`nuclear` (including linkage groups), `mitochondrion`, `plastid`, or NCBI's own value such as `plasmid`). The reports are fetched in batches of genomes, one NCBI request per batch (`sequence_report_batch_size`, default 200); genomes NCBI returns no report for are listed in each batch's `missing.txt` and counted in `sequences.log.tsv`. A sequence is labelled as an organelle from its FASTA header only when NCBI has no label for it. Organelle sequences stay in the shards and are also listed in `metadata/<source>.organelles.tsv`.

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

The local profile uses 4 cores, builds the tools' conda environments automatically (`workflow/envs/`), and allows at most 2 parallel NCBI downloads. With the default `config.yaml`, it builds a **test catalogue**: 12 random genomes and tiny shards, in about 6 minutes. The results are in `catalogue/dev/`:

```bash
column -t -s $'\t' catalogue/dev/release/summary.tsv
column -t -s $'\t' catalogue/dev/release/validation.tsv
```

## Configuration

| File | Purpose | In Git |
|---|---|---|
| `config.yaml` | Sources, filters, shard limits, test subset | yes |
| `workflow/config/hpc.yaml` | Overrides for a full build (real shard limits, no subset) | yes |
| `workflow/config/local.yaml` | Machine-specific settings, e.g. `data_dir` on the cluster. Read automatically if present. See `local.example.yaml` | **no** |
| `workflow/profiles/local/` | How Snakemake runs on a workstation (test subset) | yes |
| `workflow/profiles/dandy/` | Full builds on a dandy sandbox node (includes `hpc.yaml`) | yes |

Settings on the command line (`--config`, `--configfile`) override all of these.

### Builds and folders

- `catalogue.version` is the name of a build. It is `dev` while developing, so one folder is reused. For a release, give it a name, e.g. `2027-06`. The NCBI snapshot dates are recorded separately in `versions.tsv`.
- `catalogue.output_dir` holds the small files: metadata, taxonomy, logs, reports.
- `catalogue.data_dir`, if set, holds the large files away from the code:

```
<data_dir>/
├── work/<version>/        genomes and shards while building (pipeline only)
└── releases/
    ├── <version>/         published release, read-only
    └── latest -> <version>
```

Without `data_dir`, these go to `<output_dir>/<version>/data/` and `<output_dir>/releases/`.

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
├── shards/<source>/              *.fas.gz, .fai, .gzi
├── taxonomy/acc2taxid/<source>.acc2taxid.gz
├── taxonomy/taxdump/             nodes.dmp, names.dmp, merged.dmp, delnodes.dmp, TAXDUMP_DATE
├── versions.tsv  summary.tsv  validation.tsv  config.used.yaml
└── MANIFEST.sha256               check with: sha256sum -c MANIFEST.sha256
```

Always use the taxdump shipped with a release together with its acc2taxid files, because NCBI merges and deletes taxIDs between taxonomy versions.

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
- Full-scale builds on dandy (KU) are being set up: `workflow/profiles/dandy` is prepared but not yet tested.

## License

MIT, see [LICENSE](LICENSE).
