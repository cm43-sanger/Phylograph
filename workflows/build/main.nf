#!/usr/bin/env nextflow

include { PROCESS_ASSEMBLIES } from "./subworkflows/process_assemblies.nf"
include { INFER_PHYLOTYPES } from "./subworkflows/infer_phylotypes.nf"
include { BUILD_GRAPHS } from "./subworkflows/build_graphs.nf"

params.help = false

// TODO: seperate clustering into own worfklow: build accepts just phylotypes CSV

// TODO: try longer kmer lengths
// TODO: just use all threads for induction otherwise it stalls
// TODO: induction is a huge thread-limited bottleneck: get unitigs in batches of 128 then induce again on their combination (no-op if only one of them)

def parsePositiveNumber ( args, name )
{
    def arg = args[name]
    def val = -1.0
    if ( arg?.toString()?.isDouble() )
        val = arg as double
    if ( ( ! Double.isFinite(val) ) || val <= 0.0 )
        error("$name must be a positive number (got $arg)")
    return val
}

def parsePositiveInteger ( args, name )
{
    def arg = args[name]
    def val = -1
    if ( arg?.toString()?.isInteger() )
        val = arg as int
    if ( val <= 0 )
        error("$name must be a positive integer (got $arg)")
    return val
}

def parseFile ( args, name )
{
    def arg = args[name]
    def val = file(arg)
    if ( ! val.exists() )
        error "$name file does not exist: $arg"
    return val
}

def loadManifest ( manifest )
{
    def assemblies = new HashSet()
    def filenames = new HashSet()
    def row_num = 0
    return channel
        .fromPath ( manifest )
        .splitCsv ( header: true )
        .map {
            row ->
                ++row_num
                if ( row.name =~ /\W/ )
                    error "Invalid name in row $row_num: \"${row.name}\" (must only contain word characters)"
                if ( ! assemblies.add(row.name) )
                    error "Duplicate name in row $row_num: \"${row.name}\""
                def fasta = file(row.file)
                if ( ! fasta.isAbsolute() )
                    error "File path in row $row_num is not absolute: \"${row.file}\""
                if ( ! fasta.exists() )
                    error "File in row $row_num does not exist: \"${row.file}\""
                if ( ! filenames.add(fasta.name) )
                    error "Duplicate file basename in row $row_num: \"${row.file}\""
                [row.name, fasta]
        }
}

def publishIntermediate ( result, args )
{
    return args.keep_intermediate ? result : null
}

process CONVERT_PHYLOTYPES {
    input:
    path    "in_manifest/*"
    path    "in_phylotypes/*"

    output:
    path    "phylotypes.csv.gz",    emit:   "phylotypes"
    path    "manifests/*.tsv",      emit:   "phylotype_manifests"

    script:
    """
    convert_phylotypes.py                       \
        --in_manifest       in_manifest/*       \
        --in_phylotypes     in_phylotypes/*     \
        --out_phylotypes    phylotypes.csv.gz   \
        --out_manifest_dir  manifests/
    """
}

workflow {
    main:

    def args = [
        manifest:               null,
        hash_scale:             null,
        phylotypes:             null,
        kmer_length:            21,
        keep_intermediate:      false,
        rep_threshold:          0.001,
        neighborhood_radius:    0.01,
        min_cluster_size:       5,
        help:                   false,
        debug_no_desnp:         false
    ]
    
    if ( params.help ) {
        System.err.println (
            """\
            ================================================================================
            PHYLOGRAPH BUILD

            Constructs a pangenome for each phylotype in a collection of assemblies, with
            optional phylotype inference.

            Usage:
              phylograph build --manifest <manifest.csv> [options]

            --------------------------------------------------------------------------------
            ARGUMENTS

            Required:
            --manifest            Input manifest CSV:
                                    • Has header with name and file columns
                                    • Names are unique
                                    • Names contain only word characters [A-Za-z0-9_]
                                    • Files are absolute paths
                                    • File basenames are unique
            --hash_scale          The sampling scale/interval for the hashes during 
                                    sketching (e.g. median genome length / 1000)

            General:
            -output-dir           Output directory (see OUTPUTS)
                                    (default: "results/")
            --phylotypes          Input phylotypes CSV:
                                    • Replaces internal clustering
                                    • Has header with name and phylotype columns
                                    • Names exactly match the manifest
                                    • Phylotypes contain only word characters [A-Za-z0-9_]
            --kmer_length         Kmer length for de Bruijn graphs and sketching
                                    (default: ${args.kmer_length})
            --keep_intermediate   Keep intermediate files (see OUTPUTS)

            Sketching (pick one):
            --median_hashes       The number of hashes for the (median) genome length
                                    (e.g. 1000)
            
            Clustering:
            --rep_threshold       Maximum ANI distance for automatic representation
                                    (default: ${args.rep_threshold})
            --neighborhood_radius Maximum ANI distance between neighbouring assemblies
                                    (default: ${args.neighborhood_radius})
            --min_cluster_size    Minimum number of assemblies in a cluster/phylotype
                                    (default: ${args.min_cluster_size})

            Runtime:
            -resume               Resume a previous execution
            -help                 Show general nextflow help message and exit
            --help                Show this message and exit
            
            Debug:
            --debug_no_desnp      Skip DESNP and the second BCALM induction, using raw
                                  unitigs directly to build graphs

            --------------------------------------------------------------------------------
            OUTPUTS

            Always:
            phylotypes.csv.gz     Each assembly's name, rep and phylotype
            sketch_config.json    Config for sourmash sketching
            signatures.zip        Phylotype signatures
            graphs/*.gfa.gz       De Bruijn graph (dBG) for each phylotype
            pseqs/*.fa.gz         Psuedo-sequence for each phylotype

            Optional (if --keep_intermediate):
            stats.csv.gz          Assembly stats (if clustering)
            summary.csv.gz        Summary of assembly stats (if clustering)
            sketches.sig.gz       Assembly sketches (if clustering)
            hierarchy.h5          Assembly hierarchy (if clustering)
            graphs/!(*.gfa.gz)    Intermediate files for each phylotype pangenome
            alignments/*          Alignments of each phylotype's split genomes to dBG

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
    if ( ! args.hash_scale )
        error "Provide --hash_scale with the sampling interval"
    
    def hash_scale          = parsePositiveInteger  ( args, "hash_scale"            )
    def kmer_length         = parsePositiveInteger  ( args, "kmer_length"           )
    def rep_threshold       = parsePositiveNumber   ( args, "rep_threshold"         )
    def neighborhood_radius = parsePositiveNumber   ( args, "neighborhood_radius"   )
    def min_cluster_size    = parsePositiveInteger  ( args, "min_cluster_size"      )

    if ( ! args.phylotypes )
    {
        def max_threshold = neighborhood_radius / 5.0
        if ( rep_threshold > max_threshold )
            error "Decrease rep_threshold ($rep_threshold) relative to neighborhood_radius ($neighborhood_radius) (at most neighborhood_radius/5=$max_threshold)"
    }

    if ( args.keep_intermediate )
        System.err.println ( "Keeping intermediate files" )

    def num_cpus = Runtime
        .getRuntime ()
        .availableProcessors ()
    System.err.println ( "Using ${num_cpus} CPUs" )

    manifest_file = parseFile ( args, "manifest" )
    assembly_fasta_ch = loadManifest ( manifest_file )

    def analysis_file       = null
    def summary_file        = null
    def sketches_file       = null
    def hierarchy_file      = null
    def raw_phylotypes_file = null
    if ( args.phylotypes )
        raw_phylotypes_file = parseFile ( args, "phylotypes" )
    else 
    {
        // TODO: I'm not sure this processing step is necessary - reps no longer have external meaning so we can just sort by descending sketch size when clustering.
        PROCESS_ASSEMBLIES ( manifest_file, assembly_fasta_ch )
        analysis_file   = PROCESS_ASSEMBLIES.out.analysis
        summary_file    = PROCESS_ASSEMBLIES.out.summary

        INFER_PHYLOTYPES (
            assembly_fasta_ch,
            analysis_file,
            kmer_length,
            hash_scale,
            rep_threshold,
            neighborhood_radius,
            min_cluster_size
        )
        sketches_file       = INFER_PHYLOTYPES.out.sketches
        hierarchy_file      = INFER_PHYLOTYPES.out.hierarchy
        raw_phylotypes_file = INFER_PHYLOTYPES.out.phylotypes
    }

    CONVERT_PHYLOTYPES ( manifest_file, raw_phylotypes_file )
    phylotypes_file         = CONVERT_PHYLOTYPES.out.phylotypes
    phylotype_manifest_ch   = CONVERT_PHYLOTYPES.out.phylotype_manifests
        .flatten ()
        .map { manifest -> [manifest.simpleName, manifest] }

    BUILD_GRAPHS (
        assembly_fasta_ch,
        phylotypes_file,
        phylotype_manifest_ch,
        kmer_length,
        hash_scale,
        args.debug_no_desnp
    )

    publish:
    analysis        = publishIntermediate ( analysis_file, args )
    summary         = publishIntermediate ( summary_file, args )
    sketches        = publishIntermediate ( sketches_file, args )
    hierarchy       = publishIntermediate ( hierarchy_file, args )
    phylotypes      = phylotypes_file
    manifests       = publishIntermediate ( phylotype_manifest_ch, args ) // TODO: remove this
    raw_unitigs     = publishIntermediate ( BUILD_GRAPHS.out.phylotype_raw_unitigs_ch, args )
    sketch_config   = BUILD_GRAPHS.out.sketch_config
    signatures      = BUILD_GRAPHS.out.signatures
    desnpd_fasta    = publishIntermediate ( BUILD_GRAPHS.out.phylotype_desnpd_fasta_ch, args )
    unitigs         = publishIntermediate ( BUILD_GRAPHS.out.phylotype_unitigs_ch, args )
    graphs          = BUILD_GRAPHS.out.phylotype_graph_ch
    alignments      = publishIntermediate ( BUILD_GRAPHS.out.phylotype_alignment_ch, args )
    surjections     = BUILD_GRAPHS.out.phylotype_surject_ch
    pseqs           = BUILD_GRAPHS.out.phylotype_pseq_ch
    surject_logs    = publishIntermediate ( BUILD_GRAPHS.out.phylotype_surject_log_ch, args )
}

output {
    analysis        {}
    summary         {}
    sketches        {}
    hierarchy       {}
    phylotypes      {}
    manifests       {}
    raw_unitigs     {}
    sketch_config   {}
    signatures      {}
    desnpd_fasta    {}
    unitigs         {}
    graphs          {}
    alignments      {}
    surjections     {}
    pseqs           {}
    surject_logs    {}
}
