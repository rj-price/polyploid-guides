// The analysis layer: haplotype table and dosage diagnostics, guide calling,
// and the HTML report. All three are plain Python from bin/.

process HAPLOTYPE_TABLE {
    tag   "${meta.id}"
    label 'process_single'
    publishDir "${params.outdir}/03_haplotypes", mode: 'copy'

    input:
    tuple val(meta), path(centroids), path(fastp_json), path(cutadapt_log)

    output:
    tuple val(meta), path("${meta.id}.haplotypes.fasta")     , emit: fasta
    tuple val(meta), path("${meta.id}.haplotype_table.csv")  , emit: table
    tuple val(meta), path("${meta.id}.diagnostics.json")     , emit: diagnostics
    path "${meta.id}.haplotype_table.csv"                    , emit: table_only

    script:
    // Left out when null, so haplotype_table.py derives them from the ploidy.
    def freq_arg = params.min_haplotype_freq != null ? "--min-haplotype-freq ${params.min_haplotype_freq}" : ''
    def tol_arg  = params.dosage_tolerance   != null ? "--dosage-tolerance ${params.dosage_tolerance}"   : ''
    """
    # Reads surviving primer trimming, read straight out of the cutadapt report.
    trimmed=\$(grep -oP 'Reads written \\(passing filters\\):\\s+\\K[0-9,]+' ${cutadapt_log} \\
               | tr -d ',' | head -n1)
    trimmed=\${trimmed:-0}

    haplotype_table.py \\
        --centroids ${centroids} \\
        --sample ${meta.id} \\
        --locus ${meta.locus} \\
        --fastp-json ${fastp_json} \\
        --trimmed-count \${trimmed} \\
        --ploidy ${params.ploidy} \\
        ${freq_arg} \\
        --min-depth ${params.min_depth} \\
        ${tol_arg} \\
        --out-table ${meta.id}.haplotype_table.csv \\
        --out-fasta ${meta.id}.haplotypes.fasta \\
        --out-json ${meta.id}.diagnostics.json
    """
}

process CALL_GUIDES {
    tag   "${label}"
    label 'process_single'
    publishDir "${params.outdir}/05_guides", mode: 'copy'

    input:
    tuple val(label), path(alignment), path(table), path(mask)

    output:
    path "${label}.guide_candidates.csv", emit: csv
    path "${label}.variable_sites.tsv"  , emit: sites

    script:
    def table_arg = table.name != 'NO_TABLE' ? "--haplotype-table ${table}" : ''
    def mask_arg  = mask.name  != 'NO_MASK'  ? "--mask ${mask}" : ''
    def lowconf   = params.mode == 'align'   ? '--low-confidence' : ''
    // Null means "take the nuclease preset's own value".
    def pam_arg   = params.pam           ? "--pam ${params.pam}"                     : ''
    def side_arg  = params.pam_side      ? "--pam-side ${params.pam_side}"           : ''
    def sec_arg   = params.secondary_pam ? "--secondary-pam ${params.secondary_pam}" : ''
    def len_arg   = params.guide_length  ? "--guide-len ${params.guide_length}"      : ''
    """
    call_guides.py \\
        --alignment ${alignment} \\
        ${table_arg} \\
        ${mask_arg} \\
        ${lowconf} \\
        --label ${label} \\
        --expected-haplotypes ${params.ploidy} \\
        --nuclease ${params.nuclease} \\
        ${pam_arg} \\
        ${side_arg} \\
        ${sec_arg} \\
        ${len_arg} \\
        --min-gc ${params.min_gc} \\
        --max-gc ${params.max_gc} \\
        --sites-out ${label}.variable_sites.tsv \\
        --out ${label}.guide_candidates.csv
    """
}

process BUILD_REPORT {
    label 'process_single'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path diagnostics
    path tables
    path guide_csvs
    path crosslocus_csv

    output:
    path "report.html", emit: report

    script:
    def cross    = crosslocus_csv.name != 'NO_CROSS' ? "--crosslocus-csv ${crosslocus_csv}" : ''
    def species  = params.species        ? "--species '${params.species}'"               : ''
    def pam_arg  = params.pam            ? "--pam ${params.pam}"                         : ''
    def side_arg = params.pam_side       ? "--pam-side ${params.pam_side}"               : ''
    def sec_arg  = params.secondary_pam  ? "--secondary-pam ${params.secondary_pam}"     : ''
    def len_arg  = params.guide_length   ? "--guide-len ${params.guide_length}"          : ''
    """
    make_report.py \\
        --diagnostics ${diagnostics} \\
        --haplotype-tables ${tables} \\
        --guide-csvs ${guide_csvs} \\
        ${cross} \\
        --mode ${params.mode} \\
        --ploidy ${params.ploidy} \\
        --nuclease ${params.nuclease} \\
        ${pam_arg} \\
        ${side_arg} \\
        ${sec_arg} \\
        ${len_arg} \\
        ${species} \\
        --run-id "${workflow.runName}" \\
        --out report.html
    """
}
