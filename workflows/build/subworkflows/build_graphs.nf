def keepColumn ( rows_ch, column )
{
    return rows_ch
        .map { row -> [row[0], row[column]] }
}

process INDUCE {
    conda       "bioconda::bcalm=2.2.3"
    container   "quay.io/biocontainers/bcalm:2.2.3--h5ca1c30_8"
    label       "cpus_4"

    input:
    tuple                       \
        val (phylotype      ),  \
        path("assemblies/*" ),  \
        val (k              )

    output:
    tuple                                       \
        val (phylotype                      ),  \
        path("graphs/*.raw.unitigs.fa.gz"   ),  \
        val (k                              )

    script:
    """
    mkdir       \
        graphs/
    ls                  \
        -1              \
        assemblies/*    \
    > list_files.txt
    out_base="graphs/${phylotype}.raw"
    out="\${out_base}.unitigs.fa"
    bcalm                               \
        -in             list_files.txt  \
        -kmer-size      $k              \
        -abundance-min  1               \
        -nb-cores       ${task.cpus}    \
        -out            "\$out_base"
    gzip            \
        "\${out}"
    """
}

process SIGN {
    conda       "conda-forge::sourmash_plugin_branchwater=0.9.14"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"
    label       "cpus_4"

    input:
    path    "unitigs/*"
    val     k
    val     hash_scale

    output:
    path    "sketch_config.json",   emit:   "sketch_config"
    path    "signatures.zip",       emit:   "signatures"

    script:
    """
    printf                          \
        '{"k":$k,"hash_scale":$hash_scale}' \
    > sketch_config.json
    echo                                        \
        "name,genome_filename,protein_filename" \
    > manifest.csv
    for file in unitigs/*; do
        name=\$(basename "\$file" .raw.unitigs.fa.gz)
        echo                    \
            "\$name,\$file,"    \
        >> manifest.csv
    done
    params="k=$k,scaled=$hash_scale,dna"
    sourmash scripts manysketch         \
        --output        signatures.zip  \
        --param-string  "\$params"      \
        --cores         ${task.cpus}    \
        manifest.csv
    """
}

process DESNP {
    container   "phylograph-tools:latest"

    input:
    tuple                           \
        val (phylotype          ),  \
        path("raw.unitigs.fa.gz"),  \
        val (k                  )

    output:
    tuple                               \
        val (phylotype              ),  \
        path("graphs/*.desnpd.fa.gz"),  \
        val (k                      )

    script:
    """
    mkdir       \
        graphs/
    out="graphs/${phylotype}.desnpd.fa.gz"
    phylograph-tools bcalm2gfa  \
        --kmer_length   $k      \
        raw.unitigs.fa.gz       \
    | phylograph-tools desnp    \
        --out_fa    "\$out"
    """
}

// TODO: combine with INDUCE somehow
process INDUCE_DESNPD {
    conda       "bioconda::bcalm=2.2.3"
    container   "quay.io/biocontainers/bcalm:2.2.3--h5ca1c30_8"
    label       "cpus_4"

    input:
    tuple                       \
        val (phylotype      ),  \
        path("desnpd.fa.gz" ),  \
        val (k              )

    output:
    tuple                                   \
        val (phylotype                  ),  \
        path("graphs/*.unitigs.fa.gz"   ),  \
        val (k                          )

    script:
    """
    mkdir       \
        graphs/
    out_base="graphs/${phylotype}"
    out="\${out_base}.unitigs.fa"
    bcalm                               \
        -in             desnpd.fa.gz    \
        -kmer-size      $k              \
        -abundance-min  1               \
        -nb-cores       ${task.cpus}    \
        -out            "\$out_base"
    gzip            \
        "\${out}"
    """
}

process TO_GFA {
    container   "phylograph-tools:latest"
    label       "cpus_4"

    input:
    tuple                       \
        val (phylotype      ),  \
        path("unitigs.fa.gz"),  \
        val (k              )

    output:
    tuple                               \
        val (phylotype              ),  \
        path("graphs/*.dbg.gfa.gz"  ),  \
        val (k                      )

    script:
    """
    mkdir       \
        graphs/
    phylograph-tools bcalm2gfa      \
        --kmer_length   $k          \
        unitigs.fa.gz               \
    | pigz                          \
        --processes ${task.cpus}    \
    > "graphs/${phylotype}.dbg.gfa.gz"
    """
}

// TODO: collate into chunks of e.g. 256 then recombine gafs in SURJECT
// TODO: make GraphAligner output minimap2 style difference (cs) string rather than cg/qs combo?
// TODO: add parameter for min_len
process MAP {
    container   "pg-graphaligner:latest"
    label       "cpus_all"

    input:
    tuple                       \
        val (phylotype      ),  \
        path("dbg.gfa.gz"   ),  \
        val (k              ),  \
        path("manifest.tsv" ),  \
        path("in/*"         )

    output:
    tuple                                   \
        val (phylotype                  ),  \
        path("dbg.gfa.gz"               ),  \
        path("alignments/*.split.gaf.gz")

    script:
    """
    mkdir           \
        alignments/
    out="alignments/${phylotype}.split.gaf.gz"
    split_contigs_manifest.py                   \
        --manifest      manifest.tsv            \
        --asm_dir       in/                     \
        --min_len       1000                    \
        --kmer_length   $k                      \
    | GraphAligner                              \
        --graph                 dbg.gfa.gz      \
        --reads                 -               \
        --alignments-out        "\$out"         \
        --preset                dbg             \
        --gaf-query-sequence                    \
        --threads               ${task.cpus}
    """
}

process SURJECT {
    container   "phylograph-tools:latest"
    label       "cpus_4"

    input:
    tuple                           \
        val (phylotype          ),  \
        path("dbg.gfa.gz"       ),  \
        path("alignments.gaf.gz")

    output:
    tuple                                   \
        val (phylotype                  ),  \
        path("graphs/*.surject.gfa.gz"  ),  \
        path("pseqs/*.fa.gz"            ),  \
        path("graphs/*.surject.err.txt" )

    script:
    """
    mkdir       \
        temp/   \
        graphs/ \
        pseqs/
    trap                \
        'rm -rf temp/'  \
        EXIT
    gaf="temp/alignments.gaf"
    zcat                    \
        alignments.gaf.gz   \
        > "\$gaf"
    surject="graphs/${phylotype}.surject.gfa.gz"
    pseq="pseqs/${phylotype}.fa.gz"
    log=graphs/${phylotype}.surject.err.txt
    phylograph-tools surject        \
        --in_gaf    "\$gaf"         \
        --out_pseq  "\$pseq"        \
        dbg.gfa.gz                  \
    2> "\$log"                      \
    | pigz                          \
        --processes ${task.cpus}    \
    > "\$surject"
    """
}

workflow BUILD_GRAPHS {
    take:
    assembly_fasta_ch
    phylotypes_file
    phylotype_manifest_ch
    k
    hash_scale
    debug_no_desnp

    main:
    assembly_phylotype_ch = phylotypes_file
        .splitCsv ( header: true )
        .filter { row -> row.phylotype }
        .map { row -> [row.name, row.phylotype] }
    assembly_phylotype_fasta_ch = assembly_phylotype_ch
        .join ( assembly_fasta_ch )
    phylotype_fastas_ch = assembly_phylotype_fasta_ch
        .map { _assembly, phylotype, fasta -> [phylotype, fasta] }
        .groupBy ( )
    phylotype_raw_unitigs_k_ch = INDUCE (
        phylotype_fastas_ch
            .map { phylotype, fastas -> [phylotype, fastas, k] }
    )
    raw_unitigs = phylotype_raw_unitigs_k_ch
        .map { _phylotype, unitigs, _k -> unitigs }
        .collect()
    SIGN ( raw_unitigs, k, hash_scale )
    if ( debug_no_desnp ) {
        System.err.println ( "DEBUG: no desnp" )
        phylotype_desnpd_fasta_k_ch = channel.empty ( )
        phylotype_unitigs_k_ch = phylotype_raw_unitigs_k_ch
    } else {
        phylotype_desnpd_fasta_k_ch = DESNP ( phylotype_raw_unitigs_k_ch )
        phylotype_unitigs_k_ch = INDUCE_DESNPD ( phylotype_desnpd_fasta_k_ch )
    }
    phylotype_graph_k_ch = TO_GFA ( phylotype_unitigs_k_ch )
    phylotype_graph_alignment_ch = MAP (
        phylotype_graph_k_ch
            .join ( phylotype_manifest_ch )
            .join ( phylotype_fastas_ch )
    )
    phylotype_surject_pseq_log_ch = SURJECT ( phylotype_graph_alignment_ch )

    emit:
    phylotype_raw_unitigs_ch  = keepColumn ( phylotype_raw_unitigs_k_ch, 1 )
    sketch_config           = SIGN.out.sketch_config
    signatures              = SIGN.out.signatures
    phylotype_desnpd_fasta_ch = keepColumn ( phylotype_desnpd_fasta_k_ch, 1 )
    phylotype_unitigs_ch      = keepColumn ( phylotype_unitigs_k_ch, 1 )
    phylotype_graph_ch        = keepColumn ( phylotype_graph_k_ch, 1 )
    phylotype_alignment_ch    = keepColumn ( phylotype_graph_alignment_ch, 2 )
    phylotype_surject_ch      = keepColumn ( phylotype_surject_pseq_log_ch, 1 )
    phylotype_pseq_ch         = keepColumn ( phylotype_surject_pseq_log_ch, 2 )
    phylotype_surject_log_ch  = keepColumn ( phylotype_surject_pseq_log_ch, 3 )
}
