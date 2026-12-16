
nextflow.enable.dsl=2

params.in = 'psc.faa'
params.out = 'hmmsearch.tblout'
params.dom_out = 'hmmsearch.domtblout'
params.no_tc = false
params.dom = false
params.block = 100000

process hmmsearch {
    errorStrategy 'retry'
    maxRetries 5
    // psc.faa is length-sorted, so the first blocks carry ~10x the residues of
    // later ones and need far more than the 1 CPU most blocks finish with.
    // Escalate CPUs on each retry (1, 4, 16) and scale memory with them, as
    // each hmmsearch worker thread adds its own memory footprint. The first
    // attempt must stay at 1 CPU: --cpu is part of the script, so changing it
    // would invalidate the -resume cache of every already completed block.
    // Walltime stays at Katana's default 12h (shorter queue waits) while CPUs
    // are escalated, and only grows (24h, 36h, ...) once CPUs are maxed out.
    cpus { Math.min(4 ** (task.attempt - 1), 16) as int }
    memory { 4.GB * task.cpus }
    time { 12.h * Math.max(task.attempt - 2, 1) }

    input:
    path('input.faa')

    output:
    path('hmm.tblout'), emit: tblout
    path('hmm.dom.tblout'), optional: true, emit: domtblout

    script:
    def pathDb = java.nio.file.Paths.get(params.db).toAbsolutePath().normalize()
    def useTC = params.no_tc ? false : true
    def useDom = params.dom ? true : false
    def paramTC = useTC ? "--cut_tc" : "-E 1E-10"
    def paramDom = useDom ? "--domtblout hmm.dom.tblout" : ""
    """
    hmmsearch ${paramTC} -o /dev/null --noali --tblout hmm.tblout ${paramDom} --cpu ${task.cpus} "${pathDb}" input.faa
    """
}

workflow {
    def pathInput = java.nio.file.Paths.get(params.in).toAbsolutePath().normalize()
    def pathDb = java.nio.file.Paths.get(params.db).toAbsolutePath().normalize()
    def pathOutput = java.nio.file.Paths.get(params.out).toAbsolutePath().normalize()
    def pathDomOutput = java.nio.file.Paths.get(params.dom_out).toAbsolutePath().normalize()
    def useTC = params.no_tc ? false : true

    println("run hmmsearch")
    println("query: ${pathInput}")
    println("DB: ${pathDb}")
    println("Output: ${pathOutput}")
    println("Output Domain: ${pathDomOutput}")
    println("TC: ${useTC}")

    chAAs = Channel.fromPath( pathInput )
        .splitFasta( by: params.block as int, file: true )

    hmmsearch(chAAs)

    hmmsearch.out.tblout.collectFile( sort: false, name: pathOutput, skip: 3, keepHeader: true, storeDir: '.')
    hmmsearch.out.domtblout.collectFile( sort: false, name: pathDomOutput, skip: 3, keepHeader: true, storeDir: '.')
}
