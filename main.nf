#!/usr/bin/env nextflow

nextflow.enable.types   = true

include { BUILD } from "./subworkflows/build.nf"
include { MAP   } from "./subworkflows/map.nf"

// Defaults are in each workflow's args, so its help shows them
params {
    // General
    workflow:           String?
    help:               Boolean = false
    manifest:           String?
    keep_intermediate:  Boolean = false

    // Build
    hash_scale:             Integer?
    phylotypes:             String?
    kmer_length:            Integer?
    rep_threshold:          String?
    neighborhood_radius:    String?
    min_cluster_size:       Integer?
    debug_no_desnp:         Boolean = false

    // Map
    phylotypes_dir: String?

    // Decimals are strings: Double params can't be set on the command line
}

// A workflow's output channel, or an empty channel if it doesn't have one
def getEmit ( results: Map, name: String )
{
    return results.containsKey ( name ) ? results[name] : channel.empty ( )
}

workflow {
    main:
    if ( ! params.workflow )
    {
        if ( ! params.help )
            error "Provide --workflow with the workflow to run (build or map)"
        System.err.println (
            """\
            ================================================================================
            PHYLOGRAPH

            Builds a pangenome for each phylotype in a collection of genome assemblies
            (build), then maps sequencing readsets to them to make pseudo-sequences (map).

            Usage:
              nextflow run main.nf [--help] --workflow {build|map} [options]

            --------------------------------------------------------------------------------
            ARGUMENTS

            -help                 Show general nextflow help message and exit
            --workflow            Workflow to run: build or map
            --help                Show this message, or a workflow's options with
                                    --workflow, and exit

            ================================================================================\
            """
                .stripIndent ( )
        )
        System.exit ( 0 )
    }
    def results
    if ( params.workflow == "build" )
        results = BUILD ( )
    else if ( params.workflow == "map" )
        results = [ readset_files: MAP ( ) ] // MAP has one output, so returns it directly
    else
        error "Unknown workflow: \"${params.workflow}\" (must be build or map)"

    publish:
    // Build
    analysis        = getEmit ( results, "analysis" )
    summary         = getEmit ( results, "summary" )
    sketches        = getEmit ( results, "sketches" )
    hierarchy       = getEmit ( results, "hierarchy" )
    phylotypes      = getEmit ( results, "phylotypes" )
    sketch_config   = getEmit ( results, "sketch_config" )
    signatures      = getEmit ( results, "signatures" )
    phylotype_files = getEmit ( results, "phylotype_files" )
    // Map
    readset_files   = getEmit ( results, "readset_files" )
}

output {
    // Build
    analysis        {}
    summary         {}
    sketches        {}
    hierarchy       {}
    phylotypes      {}
    sketch_config   {}
    signatures      {}
    phylotype_files {
        enabled ( params.workflow == "build" )
        index { path "phylotype_files.csv"; header true }
    }
    // Map
    readset_files {
        enabled ( params.workflow == "map" )
        index { path "readset_files.csv"; header true }
    }
}
