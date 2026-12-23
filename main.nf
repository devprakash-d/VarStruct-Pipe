#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

process QC_FILTER {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path vcf

    output:
    path "filtered_normalized.vcf", emit: vcf
    path "filtered_variants.tsv",   emit: tsv
    path "qc_metrics.json",         emit: metrics

    script:
    """
    python3 ${projectDir}/scripts/01_qc_filter.py \
        --vcf ${vcf} \
        --out-dir .
    """
}

process ANNOTATE_VEP_CLINVAR {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path filtered_tsv

    output:
    path "annotated_variants.json", emit: json
    path "annotated_variants.tsv",  emit: tsv

    script:
    """
    python3 ${projectDir}/scripts/02_vep_clinvar.py \
        --input-tsv ${filtered_tsv} \
        --out-dir . \
        --email ${params.email}
    """
}

process STRUCTURAL_3D_MAP {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path annotated_json

    output:
    path "structural_context.json", emit: json
    path "structural_context.tsv",  emit: tsv
    path "renders",                 emit: renders

    script:
    """
    python3 ${projectDir}/scripts/03_pdb_swissmodel_pymol.py \
        --input-json ${annotated_json} \
        --out-dir . \
        --max-renders ${params.max_renders}
    """
}

process BUILD_SQLITE {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path filtered_tsv
    path annotated_json
    path structural_json

    output:
    path "variant_intel.db", emit: db

    script:
    """
    python3 ${projectDir}/scripts/04_build_sqlite.py \
        --filtered-tsv ${filtered_tsv} \
        --annotated-json ${annotated_json} \
        --structural-json ${structural_json} \
        --out-db variant_intel.db
    """
}

process QA_VALIDATE {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path db
    path qc_metrics
    path truth_json
    path renders

    output:
    path "qa_validation_report.json", emit: report

    script:
    """
    python3 ${projectDir}/scripts/05_qa_validate.py \
        --db ${db} \
        --qc-metrics ${qc_metrics} \
        --truth-json ${truth_json} \
        --out-json qa_validation_report.json
    """
}

process CLINICAL_REPORT {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path db
    path qc_metrics
    path qa_report
    path renders

    output:
    path "clinical_variant_report.html", emit: html

    script:
    """
    python3 ${projectDir}/scripts/06_make_report.py \
        --db ${db} \
        --qc-metrics ${qc_metrics} \
        --qa-report ${qa_report} \
        --out-html clinical_variant_report.html
    """
}

workflow {
    vcf_ch   = Channel.fromPath(params.vcf, checkIfExists: true)
    truth_ch = Channel.fromPath(params.truth_json, checkIfExists: true)

    qc     = QC_FILTER(vcf_ch)
    ann    = ANNOTATE_VEP_CLINVAR(qc.tsv)
    struct = STRUCTURAL_3D_MAP(ann.json)
    db     = BUILD_SQLITE(qc.tsv, ann.json, struct.json)
    qa     = QA_VALIDATE(db.db, qc.metrics, truth_ch, struct.renders)
    CLINICAL_REPORT(db.db, qc.metrics, qa.report, struct.renders)
}
