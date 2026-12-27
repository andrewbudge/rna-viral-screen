version 1.1

task viroid_blastn {
    input {
        File viroid_candidate_contigs
        String sample
        Int threads = 12
        String database = "/home/abudge/Databases/viroid/viroid_db"
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        blastn \
          -query "~{viroid_candidate_contigs}" \
          -db "~{database}" \
          -num_threads ~{threads} \
          -outfmt 6 \
          -out "~{sample}_viroid_blastn.tsv"
    >>>

    output {
        File hits = "~{sample}_viroid_blastn.tsv"
    }

    runtime {
        container: "~{sif_dir}/blast.sif"
        cpu: threads
        memory: "8G"
        disks: "local-disk 20 SSD"
        maxRetries: 2
        maxRuntime: 120
    }
}
