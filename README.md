# Phylograph [PRE-RELEASE]

Phylograph is a pipeline for building and using pangenome references for pathogen surveillance and phylogenetic analysis. It takes genome assemblies to construct pangenomes, which can then be used to analyse new sequencing readsets and generate consensus sequences for downstream analysis. It is reference-free and designed to make working with large, diverse genome collections computationally efficient.

## Installation

- Install [nextflow](https://www.nextflow.io/) >= 25.10.0 ([bioconda](https://bioconda.github.io/recipes/nextflow/README.html) is recommeded).
- Install a [nextflow-compatible containerisation platform](https://docs.seqera.io/nextflow/container) such as [docker](https://www.docker.com/) (recommended).
- Build docker images for [phyograph-tools](https://gitlab.internal.sanger.ac.uk/cm43/phylograph-tools) and the [phylograph fork of GraphAligner](https://github.com/cm43-sanger/GraphAligner). Prebuilt images will be publically available in future releases.

## Usage

Phylograph has two steps. First, `build` groups similar genome assemblies into phylotypes. For each phylotype, it constructs a pangenome represented by a de Bruijn graph (dBG) and a multiple sequence alignment (MSA) of the assemblies bases on the linearized dBG alongside kmer sketch signatures for fast average nucleotide identity (ANI) estimation. Then, `map` sketches each paired-end read set and compares to the outputs of `build` to determine the closest phylotype before aligning the reads to its dBG and appending the consensus sequences to its MSA.

In the following examples we use docker, and sketch with a kmer length of 21 and a median of 1000 hashes per genome (recommended).

### 1. Build phylotypes

In the manifest file, e.g. `asm_manifest.csv`, list each sample's name and the path to its assembled genome (draft assemblies are allowed):

```csv
name,file
asm1,/path/to/asm1
asm2,/path/to/asm2
...
```

If you have pre-determined the phylotypes, then list them in an additional CSV file, e.g. `asm_phylotypes.csv`:

```csv
name,phylotype
asm1,phylotype1
asm2,phylotype2
...
```

<!-- TODO: Maybe include the phylotypes in the manifest and activate with --phylotypes? If --phylotypes is called but empty, it's in manifest. Otherwise it's a seperate manifest file. -->

Then run the following command to write the outputs, including those used downstream by `phylograph map`, to `phylotypes_dir`:

```bash
./phylograph build                          \
  -with-docker                              \
  -output-dir           phylotypes_dir/     \
  --manifest            asm_manifest.csv    \
  --phylotypes          asm_phylotypes.csv  \
  --kmer_length         21                  \
  --median_hashes       1000
```

Alternatively, `phylograph build` will infer phylotypes via density clustering of sketch-based ANI estimates if you neglect `--phylotypes`. Run `./phylograph build --help` to list clustering-specific parameters.

### 2. Map reads

In another manifest file, e.g. `reads_manifest.csv`, list each readset's name and the paths to its paired-end read files:

```csv
name,read1,read2
reads1,/path/to/reads1_1,/path/to/reads1_2
reads2,/path/to/reads2_1,/path/to/reads2_2
...
```

Then run the following command with the outputs of `phylograph build`, in `phylotypes_dir`, to write the results to `reads_dir/`:

```bash
./phylograph map                        \
  -with-docker                          \
  -output-dir       reads_dir/          \
  --manifest        reads_manifest.csv  \
  --phylotypes_dir  phylotypes_dir/
```

## Notes

- Keep intermediate files with the `--keep_intermediate` flag.
- Select a dependency management platform with a `-with-X` flag, e.g. `-with-apptainer` or `-with-docker`.
- For additional options and output-file descriptions, use the `-help` or `--help` flags.
- Manifest CSV files can be gzipped and with any number of columns in any order as long as they include the required columns.

## License

This project is licensed under the terms of the MIT license.

## Author

[Christian Moulsdale](mailto:cm43@sanger.ac.uk)
