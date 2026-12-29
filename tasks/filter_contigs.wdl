version 1.1

task filter_contigs {
    input {
        File candidates
        String sample
        Int viroid_min_length = 150
        Int viroid_max_length = 450
        Int large_min_length = 500
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        seqkit seq -m ~{viroid_min_length} -M ~{viroid_max_length} "~{candidates}" \
          > "~{sample}_viroid_candidates.fna"
        seqkit seq -m ~{large_min_length} "~{candidates}" \
          > "~{sample}_candidates_filtered.fna"
    >>>

    output {
        File viroid_candidates = "~{sample}_viroid_candidates.fna"
        File large_candidates = "~{sample}_candidates_filtered.fna"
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
