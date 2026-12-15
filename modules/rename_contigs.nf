// --input_type assembly: the front door for a finished assembly. Checks the
// FASTA and renames its contigs to contig_1, contig_2, ... (longest first), so
// everything after it sees the same shape of input a Flye + Medaka run gives:
// one assembly.fasta per sample with short contig names. The original names
// stay in contigs.tsv. See bin/rename_contigs.py for what is checked.
//
// Published under assembly/input/ (assembly.fasta + contigs.tsv). There is no
// assembly_info.txt for these samples: nothing here knows which contigs are
// circular or how deep they were, and the results page leaves those out
// rather than guess.
process RENAME_CONTIGS {
    tag "$sample"
    label 'process_low'
    // same image as READ_STATS (python 3 + pandas); the script is stdlib only
    container "${params.container_registry}/biocontainers/pandas:2.2.1"
    publishDir(path: { "${params.outdir}/${sample}/assembly/input" }, mode: 'copy')

    input:
    // staged in a folder of its own: the user's file may itself be called
    // assembly.fasta, and writing our assembly.fasta over that symlink would
    // overwrite the source file
    tuple val(sample), path(fasta, stageAs: 'input/*')

    output:
    tuple val(sample), path("assembly.fasta"), emit: assembly
    tuple val(sample), path("contigs.tsv"), emit: contigs

    script:
    """
    rename_contigs.py --sample "${sample}" --in "${fasta}" --out assembly.fasta --table contigs.tsv
    """
}
