nextflow.enable.dsl=2
params.outdir = 'build/nextflow-results'
params.loci = 40
params.depth = 500

process BUILD {
    input:
    path manifest
    path lockfile
    path source
    output:
    path 'cfguard'
    script:
    """
    mkdir -p crate/src
    cp ${manifest} crate/Cargo.toml
    cp ${lockfile} crate/Cargo.lock
    cp ${source}/* crate/src/
    cargo build --release --locked --manifest-path crate/Cargo.toml
    cp crate/target/release/cfguard cfguard
    """
}
process SIMULATE {
    output:
    path 'data'
    script:
    """
    python3 ${projectDir}/python/simulate.py data --loci ${params.loci} --depth ${params.depth}
    """
}
process VALIDATE {
    publishDir params.outdir, mode: 'copy'
    input:
    path binary
    path data
    output:
    path 'report'
    script:
    """
    python3 ${projectDir}/python/benchmark.py ${data}/observations.tsv ./${binary} report
    """
}
workflow {
    executable = BUILD(file("${projectDir}/Cargo.toml"), file("${projectDir}/Cargo.lock"), file("${projectDir}/src"))
    dataset = SIMULATE()
    VALIDATE(executable, dataset)
}
