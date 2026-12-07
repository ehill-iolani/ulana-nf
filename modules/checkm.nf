process CHECKM {
    tag "$sample"
    // not process_medium/process_high -- lineage_wf's pplacer tree-placement
    // step is known to need well above the 8GB process_medium gives it, even
    // with --reduced_tree (the Snakemake original never hit this because it
    // had no per-process memory cap; Nextflow's `memory` directive becomes a
    // hard `docker --memory` limit, so undersizing it here means a silent
    // OOM-kill deep inside pplacer, not a normal "out of memory" error).
    // Override per-environment with `-c` / `process { withName: CHECKM {...} }`.
    // cpus   = 4
    // memory = '16.GB'
    // time   = '4.h'
    // 1.2.10 or later: up to 1.2.7, --reduced_tree can loop forever picking a
    // marker set when the preferred one isn't in the reduced tree. It did on
    // every Campylobacter jejuni assembly (UID3097 -> UID3076 -> UID3076),
    // printing "Finished processing 0 of 1 bins" until the time limit.
    // 1.3.0 replaces pplacer and drops --reduced_tree, so it isn't a tag bump
    container "${params.container_registry}/biocontainers/checkm-genome:1.2.10--pyhdfd78af_0"
    publishDir(path: { "${params.outdir}/${sample}/qc/checkm" }, mode: 'copy')

    input:
    tuple val(sample), path(assembly)
    path checkm_db

    output:
    tuple val(sample), path("summary.tsv"), emit: summary

    script:
    // checkm insists on scanning a whole directory of genomes (-x fasta), not
    // a single file path, so it has to be staged into its own bin/ dir first.
    // `data setRoot` has to be re-run against CHECKM_DB's published directory
    // in every task -- each task starts from a fresh container, so nothing
    // from a prior `setRoot` call persists between tasks.
    // The db is copied (-L: dereference Nextflow's staging symlink) to task-local
    // disk first: on Google Batch the staged input is a gcsfuse-backed path, and
    // setRoot rewrites the db's manifest in place, which fails there with
    // "OSError: [Errno 116] Stale file handle"
    """
    mkdir -p bin
    cp ${assembly} bin/${sample}.fasta

    cp -rL ${checkm_db} checkm_data_local
    checkm data setRoot checkm_data_local
    checkm lineage_wf --reduced_tree -t ${task.cpus} -x fasta bin .
    checkm qa -o 2 --tab_table -t ${task.cpus} -f summary.tsv lineage.ms .
    """
}
