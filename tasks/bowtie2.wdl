version 1.1

task bowtie2 {
    input {
        File read1
        File read2
        File contigs
        String sample
        Int threads = 12
        Int memory_gb = 8
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        bowtie2-build --threads ~{threads} "~{contigs}" "~{sample}_contigs"
        bowtie2 -p ~{threads} -x "~{sample}_contigs" \
          -1 "~{read1}" -2 "~{read2}" \
          | samtools sort -@ ~{threads} -o "~{sample}_mapped.bam" -
        samtools index "~{sample}_mapped.bam"
        samtools coverage "~{sample}_mapped.bam" > "~{sample}_coverage.tsv"
    >>>

    output {
        File bam = "~{sample}_mapped.bam"
        File bai = "~{sample}_mapped.bam.bai"
        File coverage = "~{sample}_coverage.tsv"
    }

    runtime {
        container: "file://~{sif_dir}/align.sif"
        cpu: threads
        memory: "~{memory_gb}G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 240
    }
}
