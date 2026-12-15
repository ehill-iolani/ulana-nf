#!/usr/bin/env nextflow
/*
 * ULANA-HT-NF -- bacterial whole-genome assembly and characterization from
 * Oxford Nanopore long reads. Nextflow DSL2 reimplementation of ulana-ht
 * (https://github.com/ehill-iolani/ulana-ht), keeping the same steps/toggles
 * and following edna-ont-nf's conventions so both pipelines share one
 * samplesheet schema and one launch pattern for the shared submission hub.
 */

nextflow.enable.dsl = 2

include { ULANA_WGS   } from './workflows/ulana_wgs.nf'
include { MERGE_FASTQ } from './modules/merge_fastq.nf'
include { CHOPPER     } from './modules/chopper.nf'
include { READ_STATS; READ_STATS_REPORT } from './modules/read_stats.nf'

// ---- top-level params (override via -params-file or --flag) ----
// tool params (chopper_q, flye_mode, medaka_model, ...) and the enable_*
// toggles all live in nextflow.config, not here -- anything read directly
// inside an included module or workflow script must be set there to be
// reliably visible by the time that module/workflow script runs
params.input  = null   // path to samplesheet.csv (sample,fastq[,organism,strain,locus_tag], or sample,fasta with --input_type assembly); fastq globs resolve relative to the launch dir, not the CSV's location
params.outdir = "results"
params.help   = false

def helpMessage() {
    log.info """
    ULANA-HT-NF -- bacterial WGS assembly and characterization (ONT)
    ------------------------------------------------------------------
    Usage:
      nextflow run main.nf --input samplesheet.csv --outdir results

    Required:
      --input       CSV: sample,fastq (a fastq file or glob), plus
                    organism,strain,locus_tag for --enable_genbank.
                    With --input_type assembly: sample,fasta (one FASTA file per sample)

    Start from reads or from an assembly:
      --input_type  reads (default): filter, assemble, polish, annotate. assembly: a finished
                    bacterial assembly (sample,fasta); only the steps from annotation on run,
                    and --enable_genbank isn't supported (default ${params.input_type})

    Key optional toggles (all default to the ulana-ht Snakemake defaults):
      --enable_read_stats read length/Q-score summary before vs. after filtering (default ${params.enable_read_stats})
      --enable_downsampling  subsample very deep samples to --target_coverage before assembly (default ${params.enable_downsampling})
      --enable_medaka     polish the Flye assembly with Medaka (default ${params.enable_medaka})
      --enable_bandage    render a PNG of the Flye assembly graph (default ${params.enable_bandage})
      --enable_prokka     annotate with Prokka (default ${params.enable_prokka})
      --enable_checkm     QC with CheckM (default ${params.enable_checkm})
      --enable_id_genes   extract 16S/dnaA/rpoB from Prokka output, requires --enable_prokka (default ${params.enable_id_genes})
      --enable_amrfinder  AMR detection with AMRFinderPlus, requires --enable_prokka (default ${params.enable_amrfinder})
      --enable_genbank    GenBank submission files (.sqn, feature table, validation report), requires --enable_prokka
                          and organism + locus_tag samplesheet columns (default ${params.enable_genbank})
      --genbank_template  NCBI submission template (.sbt) to build into the .sqn (optional)
      --enable_species_check  compare each assembly with NCBI type-strain genomes (skani ANI) and 16S (BLAST);
                          needs --species_db, else skipped with a warning (default ${params.enable_species_check})
      --species_db        type-strain snapshot folder from scripts/build_typestrain_db.py (local or gs://)
      --enable_species_tree  marker-gene tree of each assembly with its closest type strains (GToTree + IQ-TREE);
                          needs --enable_species_check (default ${params.enable_species_tree})

    Key tool params:
      --chopper_q / --chopper_minlength   chopper quality/length filtering (default ${params.chopper_q} / ${params.chopper_minlength})
      --target_coverage                   depth to subsample to; a sample below it keeps every read (default ${params.target_coverage})
      --genome_size                       genome size for --target_coverage, e.g. 92kb or 5.5mb (default: LRGE estimates it per sample)
      --flye_mode                         Flye read-type flag (default ${params.flye_mode})
      --medaka_model                      Medaka model name (default ${params.medaka_model})

    See nextflow_schema.json for the full parameter list.
    """.stripIndent()
}

// Two rows with the same sample name write the same output files, and
// Nextflow only notices at the first step that gathers every sample (an
// "input file name collision", about 20 min into a real run). Read the sheet
// up front so the run fails before anything is submitted. Trimmed and
// case-insensitive, like the platform's submit form.
def checkUniqueSamples(path) {
    def names = file(path, checkIfExists: true).splitCsv(header: true).collect { (it.sample ?: '').trim() }
    def repeated = names.groupBy { it.toLowerCase() }.findAll { key, group -> key && group.size() > 1 }
    if (repeated) {
        error "Samplesheet: ${repeated.values()*.first().collect { "'${it}'" }.join(', ')} used by more than one row. Each sample's outputs are named after it, so every row needs its own sample name (list one sample's several files in a single row with a glob)"
    }
}

// The path column has to match --input_type: fastq for reads, fasta for an
// assembly. A sheet with the wrong one, or both, stops the run here with the
// fix in the message, rather than as "null" file errors later
def checkPathColumn(path) {
    def rows = file(path, checkIfExists: true).splitCsv(header: true)
    if (!rows) {
        error "Samplesheet ${path}: it has no sample rows"
    }
    def have = rows[0].keySet()
    def reads = params.input_type != 'assembly'
    def want = reads ? 'fastq' : 'fasta'
    def other = reads ? 'fasta' : 'fastq'
    if (have.contains('fastq') && have.contains('fasta')) {
        error "Samplesheet: it has both a fastq and a fasta column. Use one: fastq for reads, fasta (with --input_type assembly) for a finished assembly"
    }
    if (!have.contains(want)) {
        error have.contains(other)
            ? "Samplesheet: it has a ${other} column, but --input_type ${params.input_type} reads the ${want} column. ${reads ? 'For a finished assembly, run with --input_type assembly' : 'For reads, run with --input_type reads (the default)'}"
            : "Samplesheet: the ${want} column is missing (the columns are: ${have.join(', ')})"
    }
}

def samplesheetToChannel(path) {
    checkUniqueSamples(path)
    checkPathColumn(path)
    Channel
        .fromPath(path, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            // checkIfExists doesn't catch a glob that matches zero files, so check explicitly --
            // otherwise this silently produces an empty file list downstream instead of failing
            def fq = file(row.fastq, checkIfExists: true)
            def files = fq instanceof List ? fq : [fq]
            if (files.isEmpty()) {
                error "Samplesheet row '${row.sample}': no files matched '${row.fastq}' (glob paths resolve relative to the launch directory, not the samplesheet's location)"
            }
            tuple(row.sample, fq)
        }
}

// One row per sample for --input_type assembly: tuple(sample, the FASTA). A
// sample is one file holding all of its contigs, so a glob has to match
// exactly one (the sample's reads can be several part-files; an assembly
// can't, since two files would be two assemblies)
def samplesheetToAssemblies(path) {
    checkUniqueSamples(path)
    checkPathColumn(path)
    Channel
        .fromPath(path, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!(row.fasta ?: '').trim()) {
                error "Samplesheet row '${row.sample}': the fasta column is empty"
            }
            def fa = file(row.fasta.trim(), checkIfExists: true)
            def files = fa instanceof List ? fa : [fa]
            if (files.size() != 1) {
                error "Samplesheet row '${row.sample}': '${row.fasta}' matched ${files.size()} files, but an assembly run takes exactly one FASTA file per sample (all of its contigs in one file)"
            }
            if (!(files[0].name ==~ /(?i).+\.(fa|fasta|fna|fas|fsa)(\.gz)?/)) {
                error "Samplesheet row '${row.sample}': '${files[0].name}' isn't a FASTA file name (expected .fa, .fasta, .fna, .fas or .fsa, optionally followed by .gz)"
            }
            tuple(row.sample, files[0])
        }
}

// The optional organism,strain,locus_tag columns, as tuple(sample, meta map).
// They're only read with --enable_genbank, and then organism and locus_tag
// are required: NCBI rejects a record without them, so fail here rather than
// after hours of assembly
def samplesheetMeta(path) {
    // allowlist, since the values go into Prokka's command line and into the
    // [key=value] modifiers of the GenBank FASTA headers
    def safe = /^[A-Za-z0-9 .\-_\/():,+#]+$/
    Channel
        .fromPath(path, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                organism : (row.organism ?: '').trim(),
                strain   : (row.strain ?: '').trim(),
                locus_tag: (row.locus_tag ?: '').trim(),
            ]
            if (params.enable_genbank) {
                def where = "Samplesheet row '${row.sample}'"
                if (!meta.organism) {
                    error "${where}: --enable_genbank needs an organism column (e.g. 'Pseudomonas aeruginosa', or 'Pseudomonas sp.' if the species isn't known)"
                }
                if (meta.organism.split(/\s+/).size() < 2) {
                    error "${where}: organism '${meta.organism}' needs a genus and a species, e.g. '${meta.organism} sp.' if the species isn't known"
                }
                if (!(meta.organism ==~ safe) || (meta.strain && !(meta.strain ==~ safe))) {
                    error "${where}: organism and strain may only use letters, digits, spaces and . - _ / ( ) : , + #"
                }
                // NCBI names an unnamed species by its strain ("Mycobacteroides sp. KEA-6")
                if (meta.organism.endsWith(' sp.') && !meta.strain) {
                    error "${where}: organism '${meta.organism}' needs a strain column, since NCBI names an unidentified species by its strain"
                }
                if (!meta.locus_tag) {
                    error "${where}: --enable_genbank needs a locus_tag column, the prefix NCBI assigns when you register the BioSample"
                }
                // NCBI's rule for locus tag prefixes
                if (!(meta.locus_tag ==~ /^[A-Za-z][A-Za-z0-9]{2,11}$/)) {
                    error "${where}: locus_tag '${meta.locus_tag}' isn't a valid NCBI prefix (3-12 letters and digits, starting with a letter, no underscore)"
                }
            }
            tuple(row.sample, meta)
        }
}

workflow {
    if (params.help || !params.input) {
        helpMessage()
        exit 0
    }

    if (!(params.input_type in ['reads', 'assembly'])) {
        error "--input_type '${params.input_type}' isn't one of: reads, assembly"
    }
    // GenBank prep needs Flye's assembly_info and the Flye/Medaka versions for
    // the assembly comment, which a finished assembly doesn't have
    if (params.input_type == 'assembly' && params.enable_genbank) {
        error "--enable_genbank isn't supported with --input_type assembly yet: the GenBank files are built from a Flye + Medaka run. Turn --enable_genbank off, or run from reads"
    }

    ULANA_WGS(
        params.input_type == 'assembly' ? samplesheetToAssemblies(params.input) : samplesheetToChannel(params.input),
        samplesheetMeta(params.input)
    )
}

// dev/debug entry point -- run just the merge step in isolation, e.g.:
//   nextflow run main.nf -entry MERGE_ONLY --input samplesheet.csv -profile docker
workflow MERGE_ONLY {
    if (!params.input) {
        log.error "MERGE_ONLY requires --input samplesheet.csv"
        exit 1
    }
    MERGE_FASTQ(samplesheetToChannel(params.input))
}

// Read QC only: merge -> chopper -> before/after length & Q-score summary, no
// assembly. Handy for picking --chopper_q/--chopper_minlength before
// committing to a full run:
//   nextflow run main.nf -entry READ_QC_ONLY --input samplesheet.csv --chopper_q 12 -profile docker
workflow READ_QC_ONLY {
    if (!params.input) {
        log.error "READ_QC_ONLY requires --input samplesheet.csv"
        exit 1
    }
    MERGE_FASTQ(samplesheetToChannel(params.input))
    CHOPPER(MERGE_FASTQ.out.merged)
    READ_STATS(MERGE_FASTQ.out.merged.join(CHOPPER.out.filtered))
    READ_STATS_REPORT(
        READ_STATS.out.stats.map { sample, stats, hist -> stats }.collect(),
        READ_STATS.out.stats.map { sample, stats, hist -> hist }.collect()
    )
}
