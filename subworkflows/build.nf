nextflow.enable.types   = true

include { PROCESS_ASSEMBLIES    } from "./build/process_assemblies.nf"
include { INFER_PHYLOTYPES      } from "./build/infer_phylotypes.nf"
include { BUILD_GRAPHS          } from "./build/build_graphs.nf"
include { emitIntermediate      } from "./utils.nf"
include { emitValue             } from "./utils.nf"
include { parseFile             } from "./utils.nf"
include { parsePositiveInteger  } from "./utils.nf"
include { parsePositiveNumber   } from "./utils.nf"

def loadManifest ( manifest_file: Path )
{
    def assemblies  = [:]
    def filenames   = [:]
    def row_num     = 0
    def rows        = manifest_file
        .splitCsv ( header: true )
        .collect {
            row ->
                ++row_num
                if ( row.name =~ /\W/ )
                    error "Invalid assembly name in row $row_num: \"${row.name}\" (must only contain word characters)"
                if ( assemblies[row.name] )
                    error "Duplicate assembly name in row $row_num: \"${row.name}\""
                assemblies[row.name]    = true
                if ( ! row.file.startsWith ( "/" ) )
                    error "File path in row $row_num is not absolute: \"${row.file}\""
                def fasta   = file(row.file)
                if ( ! fasta.exists() )
                    error "File path in row $row_num does not exist: \"${row.file}\""
                if ( filenames[fasta.name] )
                    error "Duplicate file basename in row $row_num: \"${row.file}\""
                filenames[fasta.name]   = true
                record ( name: row.name, fasta: fasta )
        }
    return channel.fromList ( rows )
}

process CONVERT_PHYLOTYPES {
    input:
    manifest:   Path
    phylotypes: Path

    stage:
    stageAs manifest,   "in_manifest/*"
    stageAs phylotypes, "in_phylotypes/*"

    output:
    record ( phylotypes: file("phylotypes.csv.gz"), manifests: files("manifests/*.tsv") )

    script:
    """
    convert_phylotypes.py                       \
        --in_manifest       in_manifest/*       \
        --in_phylotypes     in_phylotypes/*     \
        --out_phylotypes    phylotypes.csv.gz   \
        --out_manifest_dir  manifests/
    """
}

workflow BUILD {
    main:

    def args    = [
        manifest:               null,
        hash_scale:             null,
        phylotypes:             null,
        kmer_length:            21,
        keep_intermediate:      false,
        rep_threshold:          0.001,
        neighborhood_radius:    0.01,
        min_cluster_size:       5,
        workflow:               null,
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
              phylograph build --manifest <manifest.csv> --hash_scale <scale> [options]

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
                                    (default: ${args.kmer_length}, minimum: 21)
            --keep_intermediate   Keep intermediate files (see OUTPUTS)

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
            --debug_no_desnp      Skip DESNP, building graphs directly from raw unitigs

            --------------------------------------------------------------------------------
            OUTPUTS

            Always:
            phylotype_files.csv   Paths to each phylotype's outputs below
            phylotypes.csv.gz     Each assembly's name, rep and phylotype
            sketch_config.json    Config for sourmash sketching
            signatures.zip        Phylotype signatures
            graphs/*.gfa.gz       De Bruijn graph (dBG) for each phylotype
            pseqs/*.fa.gz         Pseudo-sequence for each phylotype

            Optional (if --keep_intermediate):
            stats.csv.gz          Assembly stats (if clustering)
            summary.csv.gz        Summary of assembly stats (if clustering)
            sketches.sig.gz       Assembly sketches (if clustering)
            hierarchy.h5          Assembly hierarchy (if clustering)
            graphs/!(*.gfa.gz)    Intermediate files for each phylotype pangenome
            alignments/*          Alignments of each phylotype's split genomes to dBG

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
    if ( args.hash_scale == null )
        error "Provide --hash_scale with the sampling interval"

    def hash_scale          = parsePositiveInteger  ( args, "hash_scale",           "Hash scale"            )
    def kmer_length         = parsePositiveInteger  ( args, "kmer_length",          "Kmer length"           )
    def rep_threshold       = parsePositiveNumber   ( args, "rep_threshold",        "Rep threshold"         )
    def neighborhood_radius = parsePositiveNumber   ( args, "neighborhood_radius",  "Neighborhood radius"   )
    def min_cluster_size    = parsePositiveInteger  ( args, "min_cluster_size",     "Minimum cluster size"  )
    def keep_intermediate   = args.keep_intermediate as Boolean
    def debug_no_desnp      = args.debug_no_desnp as Boolean

    if ( kmer_length < 21 )
        error "Kmer length must be at least 21 (got $kmer_length)"

    if ( ! args.phylotypes )
    {
        def max_threshold   = neighborhood_radius / 5.0
        if ( rep_threshold > max_threshold )
            error "Rep threshold must be at most neighborhood radius / 5 = $max_threshold (got $rep_threshold)"
    }

    if ( keep_intermediate )
        System.err.println ( "Keeping intermediate files" )

    def num_cpus    = Runtime
        .getRuntime ( )
        .availableProcessors ( )
    System.err.println ( "Using ${num_cpus} CPUs" )

    def manifest_file   = parseFile ( args, "manifest", "Manifest" )
    def assembly_ch     = loadManifest ( manifest_file )

    // Only made when inferring phylotypes by clustering
    def analysis_ch:            Channel<Path>   = channel.empty ( )
    def summary_ch:             Channel<Path>   = channel.empty ( )
    def sketches_ch:            Channel<Path>   = channel.empty ( )
    def hierarchy_ch:           Channel<Path>   = channel.empty ( )
    def raw_phylotypes_file:    Value<Path>
    if ( args.phylotypes )
        raw_phylotypes_file = channel.value ( parseFile ( args, "phylotypes", "Phylotypes file" ) )
    else
    {
        def processed   = PROCESS_ASSEMBLIES ( manifest_file, assembly_ch )
        analysis_ch     = emitValue ( processed.analysis )
        summary_ch      = emitValue ( processed.summary )

        def inferred        = INFER_PHYLOTYPES (
            assembly_ch,
            processed.analysis,
            kmer_length,
            hash_scale,
            rep_threshold,
            neighborhood_radius,
            min_cluster_size
        )
        sketches_ch         = emitValue ( inferred.sketches )
        hierarchy_ch        = emitValue ( inferred.hierarchy )
        raw_phylotypes_file = inferred.phylotypes
    }

    def converted               = CONVERT_PHYLOTYPES ( manifest_file, raw_phylotypes_file )
    def phylotypes_file         = converted
        .map { r -> r.phylotypes }
    def phylotype_manifest_ch   = converted
        .flatMap { r -> r.manifests }
        .map { manifest -> record ( phylotype: manifest.simpleName, manifest: manifest ) }

    def built   = BUILD_GRAPHS (
        assembly_ch,
        phylotypes_file,
        phylotype_manifest_ch,
        kmer_length,
        hash_scale,
        debug_no_desnp
    )

    // Each phylotype's outputs in one record. Intermediate outputs are empty
    // unless kept, so they're joined with remainder: true and left empty
    def phylotype_output_ch = built.graphs
        .join ( built.surjections, by: "phylotype" )
        .join ( built.pseqs, by: "phylotype" )
        .join ( emitIntermediate ( phylotype_manifest_ch, args ), by: "phylotype", remainder: true )
        .join (
            emitIntermediate (
                built.raw_unitigs
                    .map { r -> record ( phylotype: r.phylotype, raw_unitigs: r.unitigs ) },
                args
            ),
            by:         "phylotype",
            remainder:  true
        )
        .join ( emitIntermediate ( built.raw_graphs, args ), by: "phylotype", remainder: true )
        .join ( emitIntermediate ( built.alignments, args ), by: "phylotype", remainder: true )
        .join ( emitIntermediate ( built.surject_logs, args ), by: "phylotype", remainder: true )
        // Same fields in every record, so the CSV columns line up
        .map {
            r -> record (
                phylotype:      r.phylotype,
                manifest:       r.manifest,
                raw_unitigs:    r.raw_unitigs,
                raw_graph:      r.raw_graph,
                graph:          r.graph,
                alignment:      r.alignment,
                surjection:     r.surjection,
                pseq:           r.pseq,
                surject_log:    r.surject_log
            )
        }

    emit:
    analysis        = emitIntermediate ( analysis_ch, args )
    summary         = emitIntermediate ( summary_ch, args )
    sketches        = emitIntermediate ( sketches_ch, args )
    hierarchy       = emitIntermediate ( hierarchy_ch, args )
    phylotypes      = emitValue ( phylotypes_file )
    sketch_config   = emitValue ( built.sketch_config )
    signatures      = emitValue ( built.signatures )
    phylotype_files = phylotype_output_ch
}
