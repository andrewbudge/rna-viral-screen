version 1.1

task diamond_rvdb {
    input {
        File contigs
        String diamond_db
        String sample
        Float evalue = 1e-5
        Int max_target_seqs = 25
        Int threads = 12
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        diamond blastx \
          -d "~{diamond_db}" \
          -q "~{contigs}" \
          -o "~{sample}_rvdb_prot_hits.tsv" \
          --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp scovhsp qframe \
          --evalue ~{evalue} \
          --max-target-seqs ~{max_target_seqs} \
          --threads ~{threads}
    >>>

    output {
        File hits = "~{sample}_rvdb_prot_hits.tsv"
    }

    runtime {
        container: "file://~{sif_dir}/diamond.sif"
        cpu: threads
        memory: "32G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 120
    }
}
