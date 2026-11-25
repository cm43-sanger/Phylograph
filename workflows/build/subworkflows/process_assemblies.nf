process ANALYSE {
    conda       "bioconda::seqkit=2.13.0"
    container   "quay.io/biocontainers/seqkit:2.13.0--he881be0_0"
    label       "cpus_4"

    input:
    path    "assemblies/*"

    output:
    path    "stats.tsv.gz"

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

// TODO: don't use pandas for more lightweight docker image
process SUMMARIZE {
    input:
    path    "in_manifest/*"
    path    "in_stats/?.tsv.gz"

    output:
    path    "stats.csv.gz",     emit:   "analysis"
    path    "summary.csv.gz",   emit:   "summary"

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
    manifest
    assembly_fasta_ch

    main:
    collated_fastas = assembly_fasta_ch
        .map { _assembly, fasta -> fasta }
        .collate ( 128 )
    raw_analyses = ANALYSE ( collated_fastas )
        .collect () 
    SUMMARIZE ( manifest, raw_analyses )
    
    emit:
    analysis            = SUMMARIZE.out.analysis
    summary             = SUMMARIZE.out.summary
}
