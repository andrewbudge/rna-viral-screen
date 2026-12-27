version 1.1

task diamond_uniref50 {
    input {
        File contigs
        String uniref50_db = "/home/abudge/Databases/uniref/uniref50.dmnd"
        String sample
        Float evalue = 1e-5
        Int max_target_seqs = 25
        Int threads = 12
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        diamond blastx \
          -d "~{uniref50_db}" \
          -q "~{contigs}" \
          -o "~{sample}_uniref50_hits.tsv" \
          --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp scovhsp qframe \
          --evalue ~{evalue} \
          --max-target-seqs ~{max_target_seqs} \
          --threads ~{threads}
    >>>

    output {
        File hits = "~{sample}_uniref50_hits.tsv"
    }

    runtime {
        container: "~{sif_dir}/diamond.sif"
        cpu: threads
        memory: "32G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 240
    }
}
