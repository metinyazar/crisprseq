process BAGEL2_FC {

    tag "${meta.id}"
    label 'process_single'

    conda "python=3.11.4 pandas=2.0.3 numpy=1.25.1 scikit-learn=1.3.0 click=8.1.6"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-1ec3f69e7819b1ab3e6f57d16594eb40ed7d6792:f94a27287a1921ce0dacd411d48acff738d3ca90-0':
        'biocontainers/mulled-v2-1ec3f69e7819b1ab3e6f57d16594eb40ed7d6792:f94a27287a1921ce0dacd411d48acff738d3ca90-0' }"


    input:
    tuple val(meta), path(count_table)
    path pairs_tsv

    output:
    tuple val(meta), path("${meta.id}.foldchange"), emit: foldchange
    tuple val(meta), path("${meta.id}.normed_readcount"), emit: normed_counts
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    python ${projectDir}/bin/make_bagel2_paired_fc.py \
        --count-table ${count_table} \
        --pairs ${pairs_tsv} \
        --out-foldchange ${meta.id}.foldchange \
        --out-normed-readcount ${meta.id}.normed_readcount \
        --pseudocount 1.0 \
        --min-reads 0.0

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}