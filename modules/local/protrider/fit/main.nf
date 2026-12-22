process PROTRIDER_FIT {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/protrider.Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/protrider:1f5ded2"

    input:
    tuple val(meta), path(matrix)
    path config

    output:
    tuple val(meta), path("${prefix}")                              , emit: results
    tuple val(meta), path("${prefix}/protrider_summary.csv")        , emit: summary
    tuple val(meta), path("${prefix}/fit_parameters.csv")           , emit: fit_parameters
    tuple val("${task.process}"), val("protrider"), eval("python -c 'import importlib.metadata as m; print(m.version(\"protrider\"))'"), topic: versions, emit: versions_protrider

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.protrider"
    """
    python -c "import pandas as pd; pd.read_parquet('${matrix}').reset_index().to_csv('intensities.tsv', sep='\\t', index=False)"
    # the last value of a repeated YAML key wins: pin input, output and the full report (every tested protein) after the user's config
    cat ${config} > run_config.yml
    printf '\\ninput_intensities: intensities.tsv\\nindex_col: "gene"\\nout_dir: ${prefix}\\nreport_all: True\\n' >> run_config.yml
    export OMP_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
    # writable caches for numba (UMAP in PROTRIDER's sample-similarity step) and matplotlib, whatever the container's user
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache MPLCONFIGDIR=\$PWD/.mplconfig
    protrider run --config run_config.yml ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.protrider"
    """
    mkdir ${prefix}
    touch ${prefix}/protrider_summary.csv ${prefix}/fit_parameters.csv
    """
}
