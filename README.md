# MitoCart

MitoCart is a command-line toolkit for graph-level quality assessment of plant
mitochondrial genome assemblies in GFA format.

Current release: **0.9.0**.

## Requirements

- Linux, or WSL on Windows
- Conda
- Python 3.10, BLAST+, minimap2 and the Python libraries listed in
  `environment.yml` (installed in step 2 below)
- Optional: Bandage, needed only for `--bandage-image`

## Installation

### 1. Get the source

```bash
git clone https://github.com/Liyun-Nie/mitocart.git
cd mitocart
```

### 2. Create the conda environment

```bash
conda env create -f environment.yml
conda activate mitocart_env
```

### 3. Install the reference database

The reference database (version 2026.10) is distributed as a GitHub Release
asset, not in the repository. Run the installer once. It installs the
database into a shared directory and links it into the checkout as
`database/`.

```bash
# Download from the GitHub Release
bash scripts/install_database.sh

# Or install from a local copy of the Release asset
bash scripts/install_database.sh --archive /path/to/mitocart-db-2026.10.tar.gz
```

The default location is
`${MITOCART_DATABASE_DIR:-$HOME/.local/share/mitocart/database}/2026.10`.
If a valid copy is already installed there, the script verifies its checksums,
skips the download and only creates the link. Analysis commands stop with an
installation hint if `database/` is missing.

## Usage

```bash
python MitoCart.py --version
python MitoCart.py assess graph --help
```

Assess an assembly graph with long reads:

```bash
# Optional: path to the Bandage executable (otherwise Bandage is looked up in PATH)
export BANDAGE_PATH=/path/to/Bandage

python MitoCart.py assess graph \
  --gfa assembly.gfa \
  --reads long_reads.fq.gz \
  --output assess_results/ \
  --taxon Oryza \
  --boundary-size 3000 \
  --junction-margin 1000 \
  --threads 4 \
  --bandage-image \
  --data-type hifi
```

| Option | Meaning |
|--------|---------|
| `--gfa` | Assembly graph to assess |
| `--reads` | Long reads (FASTA or FASTQ, optionally gzip-compressed); enables the read-support layers L3 (node paths) and L4 (configuration diversity) |
| `--output` | Output directory; results are written to `graph_assess/` inside it |
| `--taxon` | Species, genus or family name used to select the reference protein set and GC range |
| `--boundary-size` | Anchor length for link baits, in bp (default 3000) |
| `--junction-margin` | Junction half-width for path baits, in bp (default 1000) |
| `--threads` | Number of BLAST threads (default 4) |
| `--bandage-image` | Draw the graph with Bandage (SVG in `L1/`) |
| `--data-type` | `hifi`, `clr` or `ont`; sets the alignment identity threshold (98%, 95% or 93%; default `hifi`) |

## Outputs

`graph_assess/` contains:

- `assessment_report.html`: self-contained HTML report
- `overall_score.tsv`: PASS/WARN/FAIL grades
- `assess_data.txt` and `summary.txt`: machine-readable summaries
- `L1/` to `L5/`: tables for each assessment layer

The HTML report records the MitoCart version.

## Tests

The public unit tests do not need sequencing reads:

```bash
python -m unittest test.test_cli_smoke test.test_public_l3_schema
python test/test_public_topology.py
```

## Citation

If you use MitoCart, please cite the GitHub repository:
https://github.com/Liyun-Nie/mitocart (v0.9.0).

## Contact

Liyun Nie (`nieliyun18@163.com`)

## License

MIT. See `LICENSE`. Copyright (c) 2026 Liyun Nie.
