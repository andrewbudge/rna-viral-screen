version 1.1

task fastp {
    input {
        File read1
        File read2
        String sample
        Int threads = 12
        Int min_length = 40
        Int quality = 20
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        fastp \
          -i "~{read1}" \
          -I "~{read2}" \
          -o "~{sample}_1.fq.gz" \
          -O "~{sample}_2.fq.gz" \
          -w ~{threads} \
          -l ~{min_length} \
          --detect_adapter_for_pe \
          -q ~{quality} \
          --json "~{sample}_fastp.json" \
          --html "~{sample}_fastp.html"
    >>>

    output {
        File read1_out = "~{sample}_1.fq.gz"
        File read2_out = "~{sample}_2.fq.gz"
        File json = "~{sample}_fastp.json"
        File html = "~{sample}_fastp.html"
    }

    runtime {
        container: "file://~{sif_dir}/align.sif"
        cpu: threads
        memory: "6G"
        disks: "local-disk 20 SSD"
        maxRetries: 2
        maxRuntime: 60
    }
}
