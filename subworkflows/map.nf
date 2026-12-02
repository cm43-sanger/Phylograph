nextflow.enable.types   = true

include { emitIntermediate  } from "./utils.nf"
include { loadFile          } from "./utils.nf"
include { parseFile         } from "./utils.nf"

def loadPhylotypeFiles ( pattern: String )
{
    def vals    = [:]
    files ( pattern )
        .each { val -> vals[val.simpleName] = val }
    return vals
}

def loadReadFromManifest ( filename: String, row_num: Integer, read_num: Integer )
{
    if ( ! filename.startsWith ( "/" ) )
        error "Read $read_num path in row $row_num is not absolute: \"$filename\""
    def val = file(filename)
    if ( ! val.exists() )
        error "Read $read_num path in row $row_num does not exist: \"$filename\""
    return val
}

def loadManifest ( manifest_file: Path )
{
    def readsets    = [:]
    def row_num     = 0
    def rows        = manifest_file
        .splitCsv ( header: true )
        .collect {
            row ->
                ++row_num
                def readset = row.name
                if ( readset =~ /\W/ )
                    error "Invalid readset name in row $row_num: \"${readset}\" (must only contain word characters)"
                if ( readsets[readset] )
                    error "Duplicate readset name in row $row_num: \"${readset}\""
                readsets[readset]   = true
                record (
                    readset:    readset,
                    read1:      loadReadFromManifest ( row.read1, row_num, 1 ),
                    read2:      loadReadFromManifest ( row.read2, row_num, 2 )
                )
        }
    return channel.fromList ( rows )
}

process SKETCH_READSETS {
    tag         "$readset"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"

    input:
    record ( readset: String, read1: Path, read2: Path )
    k:          Integer
    hash_scale: Integer

    stage:
    stageAs read1,  "read1/*"
    stageAs read2,  "read2/*"

    output:
    record ( readset: readset, sketch: file("sketches/${readset}.sig.gz") )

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

process TARGET_PHYLOTYPES {
    tag         "$readset"
    container   "biocontainers/sourmash_plugin_branchwater:0.9.14_cv1"

    input:
    record ( readset: String, sketch: Path )
    signatures: Path
    k:          Integer

    stage:
    stageAs sketch,     "sketch.sig.gz"
    stageAs signatures, "signatures/*"

    output:
    record ( readset: readset, gather: file("gathers/${readset}.csv"), target: file("targets/${readset}.txt") )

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
        signatures/*
    assign_phylotypes.py        \
        --gather    "\$gather"  \
        --target    "\$target"
    """
}

process MAP_READSETS {
    tag     "$readset"
    label   "graphaligner"
    label   "cpus_16"

    input:
    record ( readset: String, read1: Path, read2: Path, dbg: Path, surject: Path )

    stage:
    stageAs read1,      "read1/*"
    stageAs read2,      "read2/*"
    stageAs dbg,        "dbg/*"
    stageAs surject,    "surject/*"

    output:
    record ( readset: readset, alignment: file("alignments/${readset}.gaf.gz"), surject: surject )

    script:
    """
    mkdir           \
        alignments/
    out="alignments/${readset}.gaf.gz"
    GraphAligner                                \
        --graph                 dbg/*           \
        --reads                 read1/*         \
        --reads                 read2/*         \
        --alignments-out        "\$out"         \
        --preset                dbg             \
        --threads               ${task.cpus}    \
        --gaf-query-sequence                    \
        --best-alignment-only
    """
}

process INFER_PSEQ {
    tag     "$readset"
    label   "phylograph_tools"

    input:
    record ( readset: String, alignment: Path, surject: Path )

    stage:
    stageAs alignment,  "alignment.gaf.gz"
    stageAs surject,    "surject/*"

    output:
    record ( readset: readset, pseq: file("pseqs/${readset}.fa.gz") )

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
    phylograph-tools pileup     \
        --in_blunt  surject/*   \
        --out_pseq  "\$out"     \
        --pseq_name "$readset"  \
        alignment.gaf
    """
}

workflow MAP {
    main:

    def args    = [
        manifest:           null,
        phylotypes_dir:     null,
        keep_intermediate:  false,
        workflow:           null,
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
            readset_files.csv     Each readset's target phylotype and paths to its outputs below
            gathers/*.csv         Gather results for each readset
            pseqs/*.fa.gz         Pseudo-sequence of each readset in its target phylotype MSA

            Optional (if --keep_intermediate):
            sketches/*.sig.gz     Abundance-tracking sourmash sketches for each readset
            alignments/*.gaf.gz   Alignments of each readset to the target phylotype dBG

            ================================================================================\
            """
                .stripIndent ( )
        )
        System.exit ( 0 )
    }

    // Unset params are null, or false for flags
    params.each {
        name, val ->
            if ( val != null && val != false )
            {
                if ( ! args.containsKey(name) )
                    error "Unknown parameter: --$name (see available parameters with --help)"
                args[name]  = val
            }
    }

    if ( ! args.manifest )
        error "Provide --manifest with the manifest CSV path"
    if ( ! args.phylotypes_dir )
        error "Provide --phylotypes_dir with the phylotypes directory path"

    def num_cpus    = Runtime
        .getRuntime ( )
        .availableProcessors ( )
    System.err.println ( "Using ${num_cpus} CPUs" )

    def phylotypes_dir  = file(args.phylotypes_dir)
    if ( ! phylotypes_dir.exists() )
        error "Phylotypes directory does not exist: \"${args.phylotypes_dir}\""
    if ( ! phylotypes_dir.isDirectory() )
        error "Phylotypes directory exists but is not a directory: \"${args.phylotypes_dir}\""

    def sketch_config_file  = loadFile ( phylotypes_dir / "sketch_config.json", "Sketch config" )
    def sketch_config       = new groovy.json.JsonSlurper()
        .parse ( sketch_config_file ) as Map
    def k                   = sketch_config.k as Integer
    def hash_scale          = sketch_config.hash_scale as Integer
    System.err.println ( "Kmer length is $k" )
    System.err.println ( "Hash scale is $hash_scale" )

    def manifest_file       = parseFile ( args, "manifest", "Manifest" )
    def readset_reads_ch    = loadManifest ( manifest_file )

    // Each phylotype's dbg and surjected graph
    def phylotype_dbgs      = loadPhylotypeFiles ( "${phylotypes_dir}/graphs/*.dbg.gfa.gz" )
    def phylotype_surjects  = loadPhylotypeFiles ( "${phylotypes_dir}/graphs/*.surject.gfa.gz" )
    if ( phylotype_dbgs.keySet() != phylotype_surjects.keySet() )
        error "Phylotype graphs do not pair up: dbg graphs for ${phylotype_dbgs.keySet()}, surjected graphs for ${phylotype_surjects.keySet()}"
    def phylotype_graph_ch  = channel.fromList (
        phylotype_dbgs
            .keySet ( )
            .collect {
                phylotype -> record ( phylotype: phylotype, dbg: phylotype_dbgs[phylotype], surject: phylotype_surjects[phylotype] )
            }
    )

    def readset_sketch_ch   = SKETCH_READSETS ( readset_reads_ch, k, hash_scale )

    def signatures_file     = loadFile ( phylotypes_dir / "signatures.zip", "Signatures file" )
    def readset_target_ch   = TARGET_PHYLOTYPES ( readset_sketch_ch, signatures_file, k )

    // Each readset's reads with its target phylotype's graphs. Readsets with no
    // target phylotype graphs are dropped
    def readset_reads_graphs_ch = readset_target_ch
        .map { r -> record ( readset: r.readset, phylotype: r.target.text ) }
        .join ( phylotype_graph_ch, by: "phylotype" )
        .join ( readset_reads_ch, by: "readset" )

    def readset_alignment_ch    = MAP_READSETS ( readset_reads_graphs_ch )
    def readset_pseq_ch         = INFER_PSEQ ( readset_alignment_ch )

    // Each readset's outputs in one record. Readsets with no target phylotype
    // graphs have no pseq, and intermediate outputs are empty unless kept, so
    // these are joined with remainder: true and left empty
    def readset_output_ch   = readset_target_ch
        .join ( readset_pseq_ch, by: "readset", remainder: true )
        .join ( emitIntermediate ( readset_sketch_ch, args ), by: "readset", remainder: true )
        .join (
            emitIntermediate (
                readset_alignment_ch
                    .map { r -> record ( readset: r.readset, alignment: r.alignment ) },
                args
            ),
            by:         "readset",
            remainder:  true
        )
        // Same fields in every record, so the CSV columns line up
        .map {
            r -> record (
                readset:    r.readset,
                sketch:     r.sketch,
                gather:     r.gather,
                target:     r.target.text,
                alignment:  r.alignment,
                pseq:       r.pseq
            )
        }

    emit:
    readset_files   = readset_output_ch
}
