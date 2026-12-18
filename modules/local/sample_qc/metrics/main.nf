process SAMPLE_QC_METRICS {
    tag "${meta.id}"
    label 'process_small'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' ?
        'docker://ghcr.io/andreyhgl/deseq2-env:f070b01' :
        'ghcr.io/andreyhgl/deseq2-env:f070b01'}"
    
    input:
    tuple val(meta), path(metadata), path(tx2gene), path(quant, stageAs: 'quant/*')
    path tissue_markers

    output:
    tuple val(meta), path("${prefix}.Rds"),         emit: rds
    tuple val(meta), path("${prefix}_samples.tsv"), emit: samples
    tuple val(meta), path("${prefix}.log"),         emit: log
    path "versions.yml",                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def markers = tissue_markers ? "--markers ${tissue_markers}" : ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sample_qc.R \\
        --metadata ${metadata} \\
        --tx2gene ${tx2gene} \\
        --quant_dir quant \\
        --prefix ${prefix} \\
        ${markers} \\
        ${args} \\
        2>&1 | tee ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
        bioconductor-deseq2: \$(Rscript -e 'cat(as.character(packageVersion("DESeq2")))')
        bioconductor-tximport: \$(Rscript -e 'cat(as.character(packageVersion("tximport")))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.Rds ${prefix}_samples.tsv ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: stub
        bioconductor-deseq2: stub
        bioconductor-tximport: stub
    END_VERSIONS
    """
}