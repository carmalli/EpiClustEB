# EpiClustEB

**EpiClustEB** (*Epi*demiological *Clust*ering of *E*nterobacteria) is a command-line pipeline for SNP-based transmission clustering of bacterial isolates from Illumina whole-genome sequencing data.

Starting from cleaned reads and the sequence type (ST) of each isolate, it maps the reads to an ST-specific reference genome, calls and filters SNPs, masks high-density and low-complexity regions, computes pairwise SNP distances and groups the isolates into transmission clusters.

> **Current scope.** The reference genomes provided on Zenodo are assembled genomes of *Klebsiella pneumoniae* strains spanning multiple sequence types (STs) circulating and causing outbreaks in the Comunitat Valenciana (Spain). Support for other Enterobacterales is planned and will require adding the corresponding reference sets. This pipeline also works with custom references.

## Table of contents

1. [Workflow](#workflow)
2. [Requirements](#requirements)
3. [Installation](#installation)
4. [Reference genomes](#reference-genomes)
5. [Input data](#input-data)
6. [Usage](#usage)
7. [Configuration of program paths](#configuration-of-program-paths)
8. [Repository layout](#repository-layout)
9. [Troubleshooting](#troubleshooting)
10. [Uninstalling](#uninstalling)
11. [Dependencies and how to cite](#dependencies-and-how-to-cite)
12. [License and contact](#license-and-contact)

## Workflow

```
 cleaned reads (fastq.gz) + ST table (e.g: characterization table with the ST) 
          |
          v
   map_calling     Snippy: mapping, variant calling, coverage report (one run per sample)
          |
          v
   snp_alignment   quality filters -> snippy-core (chromosome only) -> dustmasker masking -> Gubbins
          |
          v
   distance        snp-dists: pairwise SNP distances
          |
          v
   clusters        transmission clusters from a SNP threshold
```

There is also an optional `coverage` subcommand that regenerates the `.coverage` and `.meancov` files needed by `snp_alignment` in case that step failed during `map_calling`.

## Requirements

- **Linux x86_64** (the bioinformatics packages are distributed through Bioconda for Linux; macOS is not tested).
- **[conda](https://docs.conda.io/en/latest/miniconda.html)** (Miniconda, Miniforge or Anaconda). Recent conda versions use the fast `libmamba` solver by default.
- **git** to download the repository.
- Disk space for the conda environment (a few GB) and for the mapping results of your samples.

All the bioinformatics tools are installed automatically in a dedicated conda environment, so there is nothing else to install by hand.

## Installation

### 1. Download the repository

```bash
git clone https://github.com/carmalli/EpiClustEB.git
cd EpiClustEB
```

Without git, download the ZIP from the green **Code** button on GitHub, unzip it and `cd` into the folder.

### 2. Create the conda environment and install the command

The recommended way is a single command:

```bash
bash install.sh --create-env
```

This script:

1. creates the conda environment from `epiclusteb_env.yml` (if it does not exist yet);
2. creates the `epiclusteb` command (and the alias `EpiClustEB`) in `~/.local/bin`, adding that folder to your `PATH` if needed. The command always runs with the Python of the EpiClustEB environment, so you **do not need to activate the environment** to use it;
3. generates `PipeModules/PipePaths/programs_path` from its template, pointing every external program to the environment (see [Configuration of program paths](#configuration-of-program-paths)).

Open a new terminal (or run `source ~/.bashrc`) and check the installation:

```bash
epiclusteb --help
```

Useful options of the installer:

| Option | Description |
|---|---|
| `--create-env` | Create the conda environment if it does not exist. |
| `--env NAME` | Use (or create) an environment with this name. If omitted, the active environment is used; otherwise `epiclusteb` or `epiclusteb_env` are searched for. |
| `--prefix DIR` | Folder where the `epiclusteb` command is created (default: `~/.local/bin`). |
| `--no-paths` | Do not touch `programs_path`. |
| `--dry-run` | Install nothing; only show what would change in `programs_path`. |
| `--uninstall` | Remove the `epiclusteb` command. |

### Alternative: create the environment manually

```bash
conda env create -f epiclusteb_env.yml     # creates the environment "epiclusteb_env"
bash install.sh                            # detects the environment and installs the command
```

The environment contains: Snippy (with snippy-core), samtools, bedtools, Qualimap (with OpenJDK 11), Gubbins, snp-sites, snp-dists, Python 3.10, pandas, numpy, scipy and Biopython.

> **Important.** The installer stores the absolute path of the repository. If you move or rename the folder, run `bash install.sh` again.

## Reference genomes

`map_calling` and `snp_alignment` need one reference genome per sequence type. A curated set of *K. pneumoniae* reference genomes (strains circulating in the Comunitat Valenciana, Spain, covering different STs) is available on Zenodo:

**DOI: [10.5281/zenodo.25489356](https://doi.org/10.5281/zenodo.25489356)**

Please check the licence and the file list on the Zenodo page before using them.

### Download

Place the files **directly** in the `references/` folder of the repository (no subfolders), which is where EpiClustEB looks by default.

**Option A, command line with `zenodo_get`** (recommended):

```bash
conda activate epiclusteb_env        # or any environment with pip
pip install zenodo_get
mkdir -p references # In case this folder does not exist
zenodo_get 10.5281/zenodo.25489356 -o references
```

**Option B, command line with wget:** open the Zenodo record, copy the link of each file and run

```bash
mkdir -p references # In case this folder does not exist
cd references
wget "https://zenodo.org/records/25489356/files/<FILE_NAME>?download=1" -O <FILE_NAME>
cd ..
```

**Option C, browser:** open <https://doi.org/10.5281/zenodo.25489356>, download the files and copy them into `references/`.

If the record provides a compressed archive, extract it so that the reference files end up directly inside `references/`:

```bash
tar -xzf <archive>.tar.gz -C references/      # or: unzip <archive>.zip -d references/
```

Check that the references are in place:

```bash
ls references/ST*_assembly_fixstart.fasta
```

If you keep the references in another location, pass it to the commands with `-r /path/to/references`.

### Expected file names

For each ST, EpiClustEB expects the following files:

| File | Used for |
|---|---|
| `ST<N>_ref_assembly_fixstart.fasta` | Complete reference (chromosome and plasmids) for mapping with Snippy. |
| `ST<N>_ref_assembly_fixstart.Chrom.fasta` | Chromosome only, for the SNP alignment. |
| `ST<N>_ref_assembly_fixstart.gff3` | Annotation. |
| `ST<N>_ref_assembly_fixstart.Chrom.dustmasker_LowComplxacclist` | Low-complexity regions of the chromosome (dustmasker), masked in the alignment. |
| `ST<N>_ref_assembly_fixstart.dustmasker_LowComplxacclist.annot` | Low-complexity regions of the complete reference. |

When there is more than one reference for the same ST (for example ST11 or ST307) the files are named `ST<N>_ref1_...`, `ST<N>_ref2_...`. By default `ref1` is used. To choose another one, give `map_calling` a two-column TSV (`ST<TAB>fasta_name`) with `--refmap`.

### Using your own references

You can add references for other STs (or other species) by following the same naming convention and placing them in `references/` (or in the folder given with `-r`). Every reference needs its chromosome-only FASTA and the dustmasker low-complexity lists.

## Input data

`map_calling` needs a tab-separated table with **exactly** these header names, one line per sample:

| SAMPLE | ST | DIR |
|---|---|---|
| KP001 | ST307 | /path/to/KP001_clean_fastq/ |
| KP002 | ST307 | /path/to/KP002_clean_fastq/ |
| KP003 | ST15 | /path/to/KP003_clean_fastq/ |

- `SAMPLE`: sample name.
- `ST`: sequence type, written as `ST<number>`. This pipeline only analyzes samples belonging to an ST that exist in the references folder.
- `DIR`: path to the directory containing the **cleaned** Illumina reads (fastq) of that sample.

Samples whose ST has no reference are reported and skipped.

This pipeline works with fastq.gz files

## Usage

The general syntax is

```bash
epiclusteb <subcommand> [options]
epiclusteb <subcommand> --help
```

### 1. Mapping and variant calling

```bash
epiclusteb map_calling -st samples.tsv -o results --jobs 3 --threads 4
```

One `ST<N>_epi/` folder is created inside `results/` for every ST. Samples that already have a complete output are skipped, so the command can be re-run after adding samples; use `--force` to repeat them anyway (e.g: in case of using another reference).

| Option | Description |
|---|---|
| `-st`, `--st_tab` | Sample table (SAMPLE, ST, DIR). **Required.** |
| `-r`, `--refs_dir` | Reference folder (default: `<repository>/references`). |
| `-o`, `--outdir` | Output folder (default: `.`). |
| `--refmap` | TSV to force the reference when an ST has several. |
| `--minfrac`, `--mincov` | Snippy thresholds (defaults 0.9 and 10). |
| `-j`, `--jobs` | Samples processed in parallel (default 2). |
| `-t`, `--threads` | Threads per job. |
| `--copy_files` | Copy the fastq files instead of creating symbolic links. |
| `--force` | Re-run samples that already have output. |
| `-v`, `--verbose` | Print the commands that are run. |

### 2. Coverage (optional)

Coverage statistics are normally produced during `map_calling`. If that step failed, regenerate them for a sample with:

```bash
epiclusteb coverage -p <sample_prefix>
```

### 3. SNP alignment

```bash
epiclusteb snp_alignment --indir results/ --threads 8
```

`--indir` accepts the folder that contains the `ST<N>_epi/` folders, one specific `ST<N>_epi/` folder, or a list of folders (to combine several datasets; use `-o` to name the analysis).

For each ST the command:

1. keeps the samples with enough quality (defaults: at least 90% of the chromosome covered at 10X and a mean depth of 30X);
2. copies the files of the samples that pass the filters to `zEPI_analysis_passFilters/`;
3. runs `snippy-core` on the chromosome only;
4. masks the low-complexity regions listed by dustmasker;
5. runs Gubbins to mask recombinant regions.

The final alignment is `ST<N>_gubbins_SNPfilt.filtered_polymorphic_sites.fasta`.

| Option | Description |
|---|---|
| `-i`, `--indir` | Folder(s) with the `map_calling` output. **Required.** |
| `-r`, `--refs_dir` | Reference folder (chromosome FASTA files are used). |
| `--min_cov10x` | Minimum % of the chromosome covered at >=10X (default 90). |
| `--min_depth` | Minimum mean depth (default 30). |
| `--min_samples` | Recommended minimum number of samples for Gubbins (default 4; only a warning). |
| `-o`, `--outdir` | Name of the output folder; useful when analysing several datasets. |
| `-t`, `--threads` | Number of threads. |

Gubbins needs enough samples to be reliable, so analyses with only a few isolates of an ST should be interpreted with caution.

### 4. SNP distances

Run this inside the `zEPI_analysis_passFilters/` folder created in the previous step. Use the filtered alignment whenever possible:

```bash
epiclusteb distance --algn_file ST15_gubbins_SNPfilt.filtered_polymorphic_sites.fasta
```

This produces the table of pairwise SNP distances (`*.snp_dist.tsv`) and a distance matrix (`*.snp_dist_matrix.csv`).

### 5. Transmission clusters

```bash
epiclusteb clusters \
    --dist_tab ST15_gubbins_SNPfilt.filtered_polymorphic_sites.snp_dist.tsv \
    --threshold 25 --linkage single
```

| Option | Description |
|---|---|
| `--dist_tab` | Distance table produced by `distance` (the distance matrix is not accepted). |
| `--threshold` | Maximum SNP distance to put two samples in the same cluster (default 25). |
| `--linkage` | `single` (a sample joins a cluster if it is within the threshold of any member, which allows chaining) or `complete` (all pairs must be within the threshold). Default: `single`. |
| `--old_list` | Table from a previous analysis, to keep the same cluster numbering when new samples are added. The table <prefix>.cluster_samples_list.tsv can be used |

Input for `--old_list`:

| Cluster | samples_in_cluster | min_dist | max_dist |
| :--- | :--- | :---: | :---: |
| Cluster_1 | HGE2_08,HGE2_16,HGE2_25,HGE2_27,HGE2_43,HGE2_45,HGE4_8,HGE5_16,HGE5_47,HGE5_62,HGE5_65,HGE6_24,HGE7_54,HGUA5_47,HGUA7_07,HGUA7_13,HGUA7_32 | 1 | 45 |



Two files are written:

- `<prefix>.cluster_samples_list.tsv`: one cluster per row, with the list of samples;
- `<prefix>.cluster_samples_table.tsv`: one sample per row, with its cluster.

The default threshold is only a starting point. Choose it according to the organism, the lineage and your epidemiological context.

## Configuration of program paths

EpiClustEB finds the external programs through `PipeModules/PipePaths/programs_path`, a file with one `name=path` per line:

```
snippy=/path/to/envs/epiclusteb_env/bin/snippy
samtools=/path/to/envs/epiclusteb_env/bin/samtools
...
```

- The repository ships only `programs_path.template`. `install.sh` copies it to `programs_path` and fills in the paths of the conda environment (`scripts/update_programs_path.py`). The generated file is specific to your machine and is ignored by git.
- A backup of the previous file is saved once as `programs_path.bak`.
- To preview the changes without installing anything: `bash install.sh --dry-run`.
- To use a different version of a program, edit its line in `programs_path` and re-run the installer with `--no-paths` so that your edit is kept.

## Repository layout

```
EpiClustEB/
├── EpiClustEB.py               main script (the `epiclusteb` command)
├── install.sh                  installer
├── epiclusteb_env.yml          conda environment
├── PipeModules/                one module per subcommand
│   └── PipePaths/
│       ├── programs_path.template
│       └── programs_path       generated by install.sh (not tracked by git)
├── scripts/
│   ├── update_programs_path.py
│   └── GetClustersUpdated.py   clustering script used by `clusters`
└── references/                 reference genomes (see "Reference genomes")
```

## Troubleshooting

| Problem | Solution |
|---|---|
| `conda: command not found` | Install Miniconda/Miniforge and run `conda init bash`, then open a new terminal. |
| `epiclusteb: command not found` | Open a new terminal or run `source ~/.bashrc`; check that `~/.local/bin` is in your `PATH`. |
| The installer cannot find the environment | List the names with `conda env list` and run `bash install.sh --env NAME`, or `bash install.sh --create-env`. |
| `No references found in ...` | Download the references (see above) or point to them with `-r /path/to/references`. |
| `programs_path` contains paths that do not exist | Run `bash install.sh` again (or `python scripts/update_programs_path.py --env-prefix <env_path>`). |
| The command stopped working after moving the folder | Run `bash install.sh` again from the new location. |
| Qualimap complains about Java | Make sure the environment includes `openjdk` (it is in `epiclusteb_env.yml`) and that you run the command through `epiclusteb`. |

If a problem persists, run the failing subcommand with `-v` (where available) and open an issue with the full error message.

## Uninstalling

```bash
bash install.sh --uninstall           # removes the epiclusteb command
conda env remove -n epiclusteb_env    # removes the conda environment (use your environment name)
```

## Dependencies and how to cite

EpiClustEB is a wrapper around existing software. If you use it, please also cite the tools that do the work:

- [Snippy](https://github.com/tseemann/snippy) and snippy-core
- [snp-dists](https://github.com/tseemann/snp-dists)
- [Gubbins](https://github.com/nickjcroucher/gubbins)
- [SAMtools](https://github.com/samtools/samtools) and [BEDTools](https://github.com/arq5x/bedtools2)
- [Qualimap](http://qualimap.conesalab.org/)
- [dustmasker](https://www.ncbi.nlm.nih.gov/books/NBK279690/) (BLAST+), used to prepare the low-complexity lists
- [SNP-sites](https://github.com/sanger-pathogens/snp-sites)

Reference genomes: Zenodo, DOI [10.5281/zenodo.25489356](https://doi.org/10.5281/zenodo.25489356).

To cite EpiClustEB itself, please reference this repository (a formal citation will be added after publication).

## License and contact

See the `LICENSE` file for the terms of use.

For questions, bug reports or feature requests, please open an [issue](https://github.com/<USER>/EpiClustEB/issues).
