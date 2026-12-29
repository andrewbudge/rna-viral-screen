version 1.1

task bbnorm {
    input {
        File read1
        File read2
        String sample
        Int target = 100
        Int min = 2
        Int passes = 1
        Int bits = 16
        String prefilter = "t"
        String ecc = "f"
        String pigz = "t"
        String unpigz = "t"
        Int memory_gb = 8
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        bbnorm.sh \
          in1="~{read1}" \
          in2="~{read2}" \
          out1="~{sample}_norm_norrna_1.fq.gz" \
          out2="~{sample}_norm_norrna_2.fq.gz" \
          target=~{target} \
          min=~{min} \
          passes=~{passes} \
          bits=~{bits} \
          prefilter="~{prefilter}" \
          ecc="~{ecc}" \
          pigz="~{pigz}" \
          unpigz="~{unpigz}" \
          -Xmx~{memory_gb - 4}g
    >>>

    output {
        File read1_out = "~{sample}_norm_norrna_1.fq.gz"
        File read2_out = "~{sample}_norm_norrna_2.fq.gz"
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
