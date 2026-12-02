nextflow.enable.types   = true

process SKETCH {
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"
    label       "cpus_16"

    input:
    assemblies: List<Path>
    k:          Integer
    hash_scale: Integer

    stage:
    stageAs assemblies, "assemblies/*"

    output:
    file("manysketch.zip")

    script:
    """
    echo                                        \
        "name,genome_filename,protein_filename" \
    > manifest.csv
    for file in assemblies/*; do
        name=\$(basename "\$file")
        echo                    \
            "\$name,\$file,"    \
        >> manifest.csv
    done
    params="k=$k,scaled=$hash_scale,dna"
    sourmash scripts manysketch         \
        --output        manysketch.zip  \
        --param-string  "\$params"      \
        --cores         ${task.cpus}    \
        manifest.csv
    """
}

process CLUSTER {
    label   "cpus_16"

    input:
    stats:          Path
    manysketches:   Bag<Path>
    rep_threshold:  Double
    eps:            Double
    min_samples:    Integer

    stage:
    stageAs stats,          "stats.csv.gz"
    stageAs manysketches,   "in_manysketches/?.zip"

    output:
    record (
        sketches:   file("sketches.sig.gz"),
        hierarchy:  file("hierarchy.h5"),
        phylotypes: file("phylotypes.csv.gz")
    )

    script:
    """
    infer_phylotypes.py                         \
        --in_stats          stats.csv.gz        \
        --out_sketches      sketches.sig.gz     \
        --out_hierarchy     hierarchy.h5        \
        --out_phylotypes    phylotypes.csv.gz   \
        --rep_threshold     $rep_threshold      \
        --eps               $eps                \
        --min_samples       $min_samples        \
        --threads           ${task.cpus}        \
        in_manysketches/*.zip
    """
}

workflow INFER_PHYLOTYPES {
    take:
    assembly_ch:    Channel<Record>
    stats:          Value<Path>
    k:              Integer
    hash_scale:     Integer
    rep_threshold:  Double
    eps:            Double
    min_samples:    Integer

    main:
    // Batches of 256 assemblies (all assemblies are known up front)
    def collated_fastas = assembly_ch
        .map { r -> r.fasta }
        .collect ( )
        .flatMap {
            fastas -> fastas
                .toList ( )
                .collate ( 256 )
        }
    def manysketches    = SKETCH ( collated_fastas, k, hash_scale )
        .collect ( )
    def clustered       = CLUSTER ( stats, manysketches, rep_threshold, eps, min_samples )

    emit:
    sketches    = clustered
        .map { r -> r.sketches }
    hierarchy   = clustered
        .map { r -> r.hierarchy }
    phylotypes  = clustered
        .map { r -> r.phylotypes }
}
