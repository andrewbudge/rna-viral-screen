version 1.1

task rnaviralspades {
    input {
        File read1
        File read2
        Int threads = 12
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        rnaviralspades.py \
          -1 "~{read1}" \
          -2 "~{read2}" \
          -o rnaviral_spades \
          -t ~{threads}
    >>>

    output {
        File contigs = "rnaviral_spades/contigs.fasta"
    }

    runtime {
        container: "file://~{sif_dir}/spades.sif"
        cpu: threads
        memory: "32G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 180
    }
}
