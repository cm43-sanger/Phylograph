nextflow.enable.types   = true

record Assembly {
    name:   String
    fasta:  Path
}

record PhylotypeManifest {
    phylotype:  String
    manifest:   Path
}

process INDUCE {
    tag         "$phylotype"
    container   "quay.io/biocontainers/bcalm:2.2.3--h5ca1c30_8"
    label       "cpus_16"
    label       "memory_16"

    input:
    record ( phylotype: String, assemblies: Bag<Path> )
    k:  Integer

    stage:
    stageAs assemblies, "assemblies/*"

    output:
    record ( phylotype: phylotype, unitigs: file("graphs/${phylotype}.raw.unitigs.fa.gz") )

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
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"
    label       "cpus_4"

    input:
    unitigs:    Bag<Path>
    k:          Integer
    hash_scale: Integer

    stage:
    stageAs unitigs,    "unitigs/*"

    output:
    record ( sketch_config: file("sketch_config.json"), signatures: file("signatures.zip") )

    script:
    """
    printf                                  \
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

process TO_GFA {
    tag     "$phylotype"
    label   "phylograph_tools"
    label   "cpus_4"

    input:
    record ( phylotype: String, unitigs: Path )
    k:      Integer
    desnp:  Boolean

    stage:
    stageAs unitigs,    "raw.unitigs.fa.gz"

    output:
    record (
        phylotype:  phylotype,
        graph:      file("graphs/${phylotype}.dbg.gfa.gz"),
        raw_graph:  file("graphs/${phylotype}.raw.gfa.gz", optional: true)
    )

    script:
    if ( desnp )
        """
        set -o pipefail
        mkdir       \
            graphs/
        mkfifo      \
            raw.gfa
        pigz                                    \
            --processes ${task.cpus}            \
        < raw.gfa                               \
        > "graphs/${phylotype}.raw.gfa.gz" &
        raw_pid=\$!
        phylograph-tools bcalm2gfa          \
            --kmer_length   $k              \
            raw.unitigs.fa.gz               \
        | tee                               \
            raw.gfa                         \
        | phylograph-tools desnp            \
        | pigz                              \
            --processes ${task.cpus}        \
        > "graphs/${phylotype}.dbg.gfa.gz"
        wait            \
            \$raw_pid
        """
    else
        """
        set -o pipefail
        mkdir       \
            graphs/
        phylograph-tools bcalm2gfa          \
            --kmer_length   $k              \
            raw.unitigs.fa.gz               \
        | pigz                              \
            --processes ${task.cpus}        \
        > "graphs/${phylotype}.dbg.gfa.gz"
        """
}

process ALIGN_ASSEMBLIES {
    tag     "$phylotype"
    label   "graphaligner"
    label   "cpus_16"

    input:
    record ( phylotype: String, graph: Path, manifest: Path, assemblies: Bag<Path> )
    k:  Integer

    stage:
    stageAs graph,      "dbg.gfa.gz"
    stageAs manifest,   "manifest.tsv"
    stageAs assemblies, "in/*"

    output:
    record ( phylotype: phylotype, alignment: file("alignments/${phylotype}.split.gaf.gz") )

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
    tag     "$phylotype"
    label   "phylograph_tools"
    label   "cpus_16"

    input:
    record ( phylotype: String, graph: Path, alignment: Path )

    stage:
    stageAs graph,      "dbg.gfa.gz"
    stageAs alignment,  "alignments.gaf.gz"

    output:
    record (
        phylotype:      phylotype,
        surjection:     file("graphs/${phylotype}.surject.gfa.gz"),
        pseq:           file("pseqs/${phylotype}.fa.gz"),
        surject_log:    file("graphs/${phylotype}.surject.err.txt")
    )

    script:
    """
    set -o pipefail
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
    fifo="temp/surject.gfa"
    mkfifo          \
        "\$fifo"
    pigz                            \
        --processes ${task.cpus}    \
    < "\$fifo"                      \
    > "\$surject" &
    surject_pid=\$!
    phylograph-tools surject        \
        --in_gaf        "\$gaf"     \
        --out_surject   "\$fifo"    \
        dbg.gfa.gz                  \
    2> "\$log"                      \
    | pigz                          \
        --processes ${task.cpus}    \
    > "\$pseq"
    wait                \
        \$surject_pid
    """
}

workflow BUILD_GRAPHS {
    take:
    assembly_ch:            Channel<Assembly>
    phylotypes_file:        Value<Path>
    phylotype_manifest_ch:  Channel<PhylotypeManifest>
    k:                      Integer
    hash_scale:             Integer
    debug_no_desnp:         Boolean

    main:
    // Each phylotype's assemblies
    def phylotype_assemblies_ch = phylotypes_file
        .flatMap {
            f -> f
                .splitCsv ( header: true )
                .findAll { row -> row.phylotype }
                .collect { row -> record ( name: row.name, phylotype: row.phylotype ) }
        }
        .join ( assembly_ch, by: "name" )
        .map { r -> tuple ( r.phylotype, r.fasta ) }
        .groupBy ( )
        .map { phylotype, fastas -> record ( phylotype: phylotype, assemblies: fastas ) }
    def raw_unitigs_ch          = INDUCE ( phylotype_assemblies_ch, k )
    def signed                  = SIGN (
        raw_unitigs_ch
            .map { r -> r.unitigs }
            .collect ( ),
        k,
        hash_scale
    )
    if ( debug_no_desnp ) {
        System.err.println ( "Skipping DESNP (--debug_no_desnp)" )
    }
    def graph_ch        = TO_GFA ( raw_unitigs_ch, k, ! debug_no_desnp )
    def alignment_ch    = ALIGN_ASSEMBLIES (
        graph_ch
            .join ( phylotype_manifest_ch, by: "phylotype" )
            .join ( phylotype_assemblies_ch, by: "phylotype" ),
        k
    )
    def surject_ch      = SURJECT (
        graph_ch
            .join ( alignment_ch, by: "phylotype" )
    )

    emit:
    raw_unitigs     = raw_unitigs_ch
    sketch_config   = signed
        .map { r -> r.sketch_config }
    signatures      = signed
        .map { r -> r.signatures }
    raw_graphs      = graph_ch
        .filter { r -> r.raw_graph != null }
        .map { r -> record ( phylotype: r.phylotype, raw_graph: r.raw_graph ) }
    graphs          = graph_ch
        .map { r -> record ( phylotype: r.phylotype, graph: r.graph ) }
    alignments      = alignment_ch
    surjections     = surject_ch
        .map { r -> record ( phylotype: r.phylotype, surjection: r.surjection ) }
    pseqs           = surject_ch
        .map { r -> record ( phylotype: r.phylotype, pseq: r.pseq ) }
    surject_logs    = surject_ch
        .map { r -> record ( phylotype: r.phylotype, surject_log: r.surject_log ) }
}
