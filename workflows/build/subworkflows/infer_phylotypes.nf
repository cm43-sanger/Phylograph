process SKETCH {
    conda       "conda-forge::sourmash_plugin_branchwater=0.9.14"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"
    label       "cpus_16"

    input:
    path    "assemblies/*"
    val     k
    val     hash_scale

    output:
    path    "manysketch.zip"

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
    label   "cpus_all"

    input:
    path    "stats.csv.gz"
    path    "in_manysketches/?.zip"
    val     k
    val     hash_scale
    val     rep_threshold
    val     eps
    val     min_samples

    output:
    path    "sketches.sig.gz",      emit:   "sketches"
    path    "hierarchy.h5",         emit:   "hierarchy"
    path    "phylotypes.csv.gz",    emit:   "phylotypes"
    path    "manifests/*.tsv",      emit:   "phylotype_manifests"

    script:
    """
    infer_phylotypes.py                         \
        --in_stats          stats.csv.gz        \
        --out_sketches      sketches.sig.gz     \
        --out_hierarchy     hierarchy.h5        \
        --out_phylotypes    phylotypes.csv.gz   \
        --out_manifest_dir  manifests/          \
        --rep_threshold     $rep_threshold      \
        --eps               $eps                \
        --min_samples       $min_samples        \
        --threads           ${task.cpus}        \
        in_manysketches/*.zip
    """
}

workflow INFER_PHYLOTYPES {
    take:
    assembly_fasta_ch
    stats
    k
    hash_scale
    rep_threshold
    eps
    min_samples

    main:
    collated_fastas = assembly_fasta_ch
        .map { _assembly, fasta -> fasta }
        .collate ( 256 )
    manysketches = SKETCH ( collated_fastas, k, hash_scale )
        .collect ()
    out = CLUSTER ( stats, manysketches, k, hash_scale, rep_threshold, eps, min_samples )
    
    emit:
    sketches    = out.sketches
    hierarchy   = out.hierarchy
    phylotypes  = out.phylotypes
}
