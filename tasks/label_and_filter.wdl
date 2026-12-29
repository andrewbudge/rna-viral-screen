version 1.1

task label_and_filter {
    input {
        File spades_contigs
        String sample
        Int min_length = 100
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        sed 's/^>/>~{sample}_spades_/' "~{spades_contigs}" \
          | seqkit seq -m ~{min_length} > "~{sample}_rnaviralspades_contigs.fna"
    >>>

    output {
        File contigs = "~{sample}_rnaviralspades_contigs.fna"
    }

    runtime {
        container: "file://~{sif_dir}/align.sif"
        cpu: 2
        memory: "2G"
        disks: "local-disk 10 SSD"
        maxRetries: 2
        maxRuntime: 60
    }
}
