# Phylograph [PRE-RELEASE]

Phylograph is a pipeline for building and using pangenome references for pathogen surveillance and phylogenetic analysis. It takes genome assemblies to construct pangenomes, which can then be used to analyse new sequencing readsets and generate consensus sequences for downstream analysis. It is reference-free and designed to make working with large, diverse genome collections computationally efficient.

## Installation

- Install [nextflow](https://www.nextflow.io/) >= 26.04.0 ([bioconda](https://bioconda.github.io/recipes/nextflow/README.html) is recommended).
- Install a [nextflow-compatible containerisation platform](https://docs.seqera.io/nextflow/container) such as [docker](https://www.docker.com/) (recommended).
- Build the docker image for [phylograph-tools](https://github.com/cm43-sanger/phylograph-tools) v0.5.1 (the version set in `nextflow.config`):

  ```bash
  docker buildx build --tag phylograph-tools:v0.5.1 --load https://github.com/cm43-sanger/phylograph-tools.git#v0.5.1
  ```

- Build the docker image for the [phylograph fork of GraphAligner](https://github.com/cm43-sanger/GraphAligner) phylograph-v0.5 (the version set in `nextflow.config`):

  ```bash
  docker buildx build --platform linux/amd64 --tag pg-graphaligner:phylograph-v0.5 --load https://github.com/cm43-sanger/GraphAligner.git#phylograph-v0.5
  ```

- Prebuilt images will be publicly available in future releases.

## Usage

Phylograph has two steps. First, `build` groups similar genome assemblies into phylotypes. For each phylotype, it constructs a pangenome represented by a de Bruijn graph (dBG) and a multiple sequence alignment (MSA) of the assemblies based on the linearized dBG alongside kmer sketch signatures for fast average nucleotide identity (ANI) estimation. Then, `map` sketches each paired-end readset and compares to the outputs of `build` to determine the closest phylotype before aligning the reads to its dBG and appending the consensus sequences to its MSA.

In the following examples we use docker, and sketch with a kmer length of 21 and a hash scale of 4000 (one hash per 4000 bases on average; around the median genome length / 1000 is recommended).

### 1. Build phylotypes

In the manifest file, e.g. `asm_manifest.csv`, list each sample's name and the path to its assembled genome (draft assemblies are allowed):

```csv
name,file
asm1,/path/to/asm1
asm2,/path/to/asm2
...
```

Names must be unique and contain only word characters (`[A-Za-z0-9_]`), and file paths must be absolute with unique basenames.

If you have pre-determined the phylotypes, then list them in an additional CSV file, e.g. `asm_phylotypes.csv`:

```csv
name,phylotype
asm1,phylotype1
asm2,phylotype2
...
```

Its names must exactly match the manifest's, and phylotypes must contain only word characters.

Then run the following command to write the outputs, including those used downstream by `phylograph map`, to `phylotypes_dir`:

```bash
./phylograph build                          \
  -with-docker                              \
  -output-dir           phylotypes_dir/     \
  --manifest            asm_manifest.csv    \
  --phylotypes          asm_phylotypes.csv  \
  --kmer_length         21                  \
  --hash_scale          4000
```

Alternatively, `phylograph build` will infer phylotypes via density clustering of sketch-based ANI estimates if you omit `--phylotypes`. Run `./phylograph build --help` to list clustering-specific parameters.

`phylotype_files.csv` in the output directory lists the paths to each phylotype's files.

### 2. Map reads

In another manifest file, e.g. `reads_manifest.csv`, list each readset's name and the paths to its paired-end read files:

```csv
name,read1,read2
reads1,/path/to/reads1_1,/path/to/reads1_2
reads2,/path/to/reads2_1,/path/to/reads2_2
...
```

Names must be unique and contain only word characters, and read paths must be absolute.

Then run the following command with the outputs of `phylograph build`, in `phylotypes_dir`, to write the results to `reads_dir/`:

```bash
./phylograph map                        \
  -with-docker                          \
  -output-dir       reads_dir/          \
  --manifest        reads_manifest.csv  \
  --phylotypes_dir  phylotypes_dir/
```

`readset_files.csv` in the output directory lists each readset's target phylotype and the paths to its files, including its pseudo-sequence.

## Notes

- Keep intermediate files with the `--keep_intermediate` flag.
- Select a dependency management platform with a `-with-X` flag, e.g. `-with-apptainer` or `-with-docker`.
- By default, every task runs on the current machine, using at most its CPUs. To submit tasks to an LSF cluster instead, add `-profile lsf`; tasks go to the cluster's default queue unless you choose one with `-process.queue <queue>`.
- For additional options and output-file descriptions, use the `-help` or `--help` flags.
- Manifest CSV files can be gzipped and with any number of columns in any order as long as they include the required columns.

## License

This project is licensed under the terms of the MIT license.

## Author

[Christian Moulsdale](mailto:cm43@sanger.ac.uk)
