nextflow.enable.types   = true

process ANALYSE {
    container   "quay.io/biocontainers/seqkit:2.13.0--he881be0_0"
    label       "cpus_4"

    input:
    assemblies: List<Path>

    stage:
    stageAs assemblies, "assemblies/*"

    output:
    file("stats.tsv.gz")

    script:
    """
    seqkit stats                            \
        --all                               \
        --basename                          \
        --skip-file-check                   \
        --tabular                           \
        --out-file          stats.tsv.gz    \
        --threads           ${task.cpus}    \
        assemblies/*
    """
}

process SUMMARIZE {
    input:
    manifest:   Path
    stats:      Bag<Path>

    stage:
    stageAs manifest,   "in_manifest/*"
    stageAs stats,      "in_stats/?.tsv.gz"

    output:
    record ( analysis: file("stats.csv.gz"), summary: file("summary.csv.gz") )

    script:
    """
    summarize_assemblies.py             \
        --in_manifest   in_manifest/*   \
        --out_stats     stats.csv.gz    \
        --out_summary   summary.csv.gz  \
        --source        seqkit          \
        --method        min             \
        --method        max             \
        --method        mean            \
        --method        median          \
        --method        std             \
        in_stats/*.tsv.gz
    """
}

workflow PROCESS_ASSEMBLIES {
    take:
    manifest_file:  Path
    assembly_ch:    Channel<Record>

    main:
    // Batches of 128 assemblies (all assemblies are known up front)
    def collated_fastas = assembly_ch
        .map { r -> r.fasta }
        .collect ( )
        .flatMap {
            fastas -> fastas
                .toList ( )
                .collate ( 128 )
        }
    def raw_analyses    = ANALYSE ( collated_fastas )
        .collect ( )
    def summarized      = SUMMARIZE ( manifest_file, raw_analyses )

    emit:
    analysis    = summarized
        .map { r -> r.analysis }
    summary     = summarized
        .map { r -> r.summary }
}
