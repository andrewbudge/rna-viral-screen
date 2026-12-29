version 1.1

task bbduk {
    input {
        File read1
        File read2
        File rrna_ref
        String sample
        Int kmer = 31
        Int memory_gb = 8
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        bbduk.sh \
          in1="~{read1}" \
          in2="~{read2}" \
          out1="~{sample}_no_rrna_1.fq.gz" \
          out2="~{sample}_no_rrna_2.fq.gz" \
          ref="~{rrna_ref}" \
          k=~{kmer} \
          stats="~{sample}_rrna_stats.txt" \
          -Xmx~{memory_gb}g
    >>>

    output {
        File read1_out = "~{sample}_no_rrna_1.fq.gz"
        File read2_out = "~{sample}_no_rrna_2.fq.gz"
        File stats = "~{sample}_rrna_stats.txt"
    }

    runtime {
        container: "file://~{sif_dir}/bbtools.sif"
        cpu: 8
        memory: "~{memory_gb}G"
        disks: "local-disk 50 SSD"
        maxRetries: 2
        maxRuntime: 240
    }
}
