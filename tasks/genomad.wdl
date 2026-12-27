version 1.1

task genomad {
    input {
        File contigs
        String sample
        String database = "/home/abudge/Databases/genomad_db"
        Int threads = 12
        Int splits = 8
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        genomad end-to-end \
          --cleanup \
          --threads ~{threads} \
          --splits ~{splits} \
          --verbose \
          "~{contigs}" \
          "~{sample}_genomad" \
          "~{database}"
    >>>

    output {
        Array[File] results = glob("~{sample}_genomad/**/*")
    }

    runtime {
        container: "~{sif_dir}/genomad.sif"
        cpu: threads
        memory: "40G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 120
    }
}
