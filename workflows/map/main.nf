#!/usr/bin/env nextflow

params.help = false

def loadFile ( filename )
{
    def val = file(filename)
    if ( ! val.exists() )
        error "File doesn't exist: $filename"
    return val
}

def loadPhylotypeFiles( pattern )
{
    def vals = files ( pattern )
    return channel
        .fromList ( vals )
        .map { val -> [val.simpleName, val] }
}

def loadReadFromManifest ( filename, row_num, read_num )
{
    def val = file(filename)
    if ( ! val.isAbsolute() )
        error "Read $read_num path in row $row_num is not absolute: \"$filename\""
    if ( ! val.exists() )
        error "Read $read_num path in row $row_num does not exist: \"$filename\""
    return val
}

def loadManifest ( manifest_file )
{
    def readsets = new HashSet()
    def row_num = 0
    return channel
        .fromPath ( manifest_file )
        .splitCsv ( header: true )
        .map {
            row ->
                ++row_num
                def readset = row.name
                if ( readset =~ /\W/ )
                    error "Invalid readset name in row $row_num: \"${readset}\" (must only contain word characters)"
                if ( ! readsets.add(readset) )
                    error "Duplicate readset name in row $row_num: \"${readset}\""
                [
                    readset, 
                    loadReadFromManifest ( row.read1, row_num, 1 ), 
                    loadReadFromManifest ( row.read2, row_num, 2 )
                ]
        }
}

def keepColumn ( rows_ch, column )
{
    return rows_ch
        .map { row -> [row[0], row[column]] }
}

def publishIntermediate ( result, args )
{
    return args.keep_intermediate ? result : null
}

process SKETCH_READSETS {
    conda       "conda-forge::sourmash_plugin_branchwater=0.9.14"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"

    input:
    tuple                       \
        val (readset    ),      \
        path("read1/*"  ),      \
        path("read2/*"  ),      \
        val (k          ),      \
        val (hash_scale )

    output:
    tuple                           \
        val (readset            ),  \
        path("sketches/*.sig.gz")

    script:
    """
    mkdir           \
        sketches/
    params="k=$k,scaled=$hash_scale,dna,abund"
    sourmash scripts singlesketch   \
        --output        -           \
        --param-string  "\$params"  \
        --name          "$readset"  \
        read1/*                     \
        read2/*                     \
    | gzip                          \
    > "sketches/${readset}.sig.gz"
    """
}

// TODO: maybe do them all at once in fastmultigather?
// TODO: switched to gather because fastgather seems broken
// TODO: combine with sketch?
process TARGET_PHYLOTYPES {
    conda       "conda-forge::sourmash_plugin_branchwater=0.9.14"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"

    input:
    tuple                           \
        val (readset            ),  \
        path("sketch.sig.gz"    ),  \
        path("signatures.zip"   ),  \
        val (k                  )

    output:
    tuple                       \
        val (readset        ),  \
        path("gathers/*.csv"),  \
        path("targets/*.txt")

    script:
    """
    mkdir           \
        gathers/    \
        targets/
    gather="gathers/${readset}.csv"
    target="targets/${readset}.txt"
    sourmash gather                 \
        --output        "\$gather"  \
        --threshold-bp  0           \
        sketch.sig.gz               \
        signatures.zip
    cat "\$gather"
    assign_phylotypes.py        \
        --gather    "\$gather"  \
        --target    "\$target"
    """
}

process MAP_READSETS {
    container   "pg-graphaligner:latest"
    label       "cpus_16"

    input:
    tuple                           \
        val (readset            ),  \
        path("read1/*"          ),  \
        path("read2/*"          ),  \
        path("dbg.gfa.gz"       ),  \
        path("surject.gfa.gz"   )

    output:
    tuple                               \
        val (readset                ),  \
        path("alignments/*.gaf.gz"  ),  \
        path("surject.gfa.gz"       )

    script:
    """
    mkdir           \
        alignments/
    out="alignments/${readset}.gaf.gz"
    GraphAligner                                \
        --graph                 dbg.gfa.gz      \
        --reads                 read1/*         \
        --reads                 read2/*         \
        --alignments-out        "\$out"         \
        --preset                dbg             \
        --threads               ${task.cpus}    \
        --gaf-query-sequence                    \
        --best-alignment-only
    """
}

// TODO: add thresholding parameters
process INFER_PSEQ {
    container   "phylograph-tools:latest"

    input:
    tuple                           \
        val (readset            ),  \
        path("alignment.gaf.gz" ),  \
        path("surject.gfa.gz"   )

    output:
    tuple                       \
        val (readset        ),  \
        path("pseqs/*.fa.gz")

    script:
    """
    mkdir       \
        pseqs/
    trap                    \
        'rm alignment.gaf'  \
        EXIT
    gunzip                  \
        -k                  \
        -f                  \
        alignment.gaf.gz
    out="pseqs/${readset}.fa.gz"
    phylograph-tools pileup         \
        --in_blunt  surject.gfa.gz  \
        --out_pseq  "\$out"         \
        --pseq_name "$readset"      \
        alignment.gaf
    """
}

workflow {
    main:

    def args = [
        manifest:           null,
        phylotypes_dir:     null,
        keep_intermediate:  false,
        help:               false
    ]

    if ( params.help ) {
        System.err.println (
            """\
            ================================================================================
            PHYLOGRAPH MAP

            Identifies the optimal phylotype for a readset and constructs a pseudo-
            sequence with respect to the multiple sequence alignment (MSA) of its de Bruijn 
            graph (dBG)

            Usage:
              phylograph map \\
                --manifest <manifest.csv> --phylotypes_dir <phylotypes/> [options]

            --------------------------------------------------------------------------------
            ARGUMENTS

            Required:
            --manifest            Input manifest CSV:
                                    • Has header with name, read1 and read2 columns
                                    • Names are unique
                                    • Names contain only word characters [A-Za-z0-9_]
                                    • Read1/read2 are absolute paths
            --phylotypes_dir      Input phylotypes directory (produced by phylograph build)

            General:
            -output-dir           Output directory (see OUTPUTS)
                                    (default: "results/")
            --keep_intermediate   Keep intermediate files (see OUTPUTS)

            Runtime:
            -resume               Resume a previous execution
            -help                 Show general nextflow help message and exit
            --help                Show this message and exit

            --------------------------------------------------------------------------------
            OUTPUTS

            Always:
            gathers/*.csv         Gather results for each readset
            targets/*.txt         Target phylotype for each readset
            pseqs/*.fa.gz         Pseudo-sequence of each readset in its target phylotype MSA

            Optional (if --keep_intermediate):
            sketches/*.sig.gz     Abundance-tracking sourmash sketches for each readset
            alignments/*.gaf.gz   Alignments of each readset to the target phylotype dBG

            ================================================================================\
            """
                .stripIndent ()
        )
        System.exit ( 0 )
    }

    params.each {
        name, val ->
            if ( ! args.containsKey(name) )
                error "Unknown parameter: --$name -- check available parameters with '--help'"
            args[name] = val
    }

    if ( ! args.manifest ) 
        error "Provide --manifest with the manifest CSV path"
    if ( ! args.phylotypes_dir ) 
        error "Provide --phylotypes_dir with the phylotypes directory path"

    def num_cpus = Runtime
        .getRuntime ()
        .availableProcessors ()
    System.err.println ( "Using ${num_cpus} CPUs" )

    def phylotypes_dir = file(args.phylotypes_dir)
    if ( ! phylotypes_dir.exists() )
        error "Phylotypes directory doesn't exist: $phylotypes_dir"
    if ( ! phylotypes_dir.isDirectory() )
        error "Phylotypes directory exists but isn't a directory: $phylotypes_dir"

    def sketch_config_file = loadFile( phylotypes_dir / "sketch_config.json" )
    def sketch_config = new groovy.json.JsonSlurper()
        .parse ( sketch_config_file )
    def k           = sketch_config.k
    def hash_scale  = sketch_config.hash_scale
    System.err.println ( "Kmer length is $k" )
    System.err.println ( "Hash scale is $hash_scale" )

    def manifest_file           = loadFile ( args.manifest )
    def readset_read1_read2_ch  = loadManifest ( manifest_file )
    
    def phylotype_dbg_ch      = loadPhylotypeFiles( phylotypes_dir / "graphs" / "*.dbg.gfa.gz" )
    def phylotype_surject_ch  = loadPhylotypeFiles( phylotypes_dir / "graphs" / "*.surject.gfa.gz" )

    def phylotype_dbg_surject_ch = phylotype_dbg_ch
        .join(
            phylotype_surject_ch,
            failOnDuplicate: true,
            failOnMismatch: true
        )

    def readset_sketch_ch = SKETCH_READSETS (
        readset_read1_read2_ch
            .map { readset, read1, read2 -> [readset, read1, read2, k, hash_scale] }
    )

    def signatures_file = loadFile( phylotypes_dir / "signatures.zip" )
    def readset_gather_target_ch = TARGET_PHYLOTYPES (
        readset_sketch_ch
            .map { readset, sketch -> [readset, sketch, signatures_file, k] }
    )

    def readset_phylotype_ch = readset_gather_target_ch
        .map {
            readset, _gather, target -> 
                def phylotype = file(target).text
                [readset, phylotype]
        }
    
    def readset_dbg_surject_ch = readset_phylotype_ch
        .map { readset, phylotype -> [phylotype, readset] }
        .combine (
            phylotype_dbg_surject_ch,
            by: 0
        )
        .map { _phylotype, readset, dbg, surject -> [readset, dbg, surject] }

    def readset_alignment_surject_ch = MAP_READSETS (
        readset_read1_read2_ch
            .join ( readset_dbg_surject_ch )
    )
    def readset_alignment_ch = keepColumn ( readset_alignment_surject_ch, 1 )

    def readset_pseq_ch = INFER_PSEQ ( readset_alignment_surject_ch )

    publish:
    sketches    = publishIntermediate ( readset_sketch_ch, args )
    gathers     = keepColumn ( readset_gather_target_ch, 1 )
    targets     = keepColumn ( readset_gather_target_ch, 2 )
    alignments  = publishIntermediate ( readset_alignment_ch, args )
    pseqs       = readset_pseq_ch
}

output {
    sketches    {}
    gathers     {}
    targets     {}
    alignments  {}
    pseqs       {}
}
