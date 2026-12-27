version 1.1

task complete_genomes_blastn {
    input {
        File contigs
        String sample
        Int threads = 12
        String database = "/home/abudge/Databases/rvdb/nuc/c_rvdb_complete_genomes_blast_db/c_rvdb_v32.1_complete_genomes"
        Float evalue = 1e-5
        Int max_target_seqs = 25
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        blastn \
          -query "~{contigs}" \
          -db "~{database}" \
          -num_threads ~{threads} \
          -evalue ~{evalue} \
          -max_target_seqs ~{max_target_seqs} \
          -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp stitle" \
          -out "~{sample}_complete_genomes_blastn.tsv"
    >>>

    output {
        File hits = "~{sample}_complete_genomes_blastn.tsv"
    }

    runtime {
        container: "~{sif_dir}/blast.sif"
        cpu: threads
        memory: "16G"
        disks: "local-disk 50 SSD"
        maxRetries: 2
        maxRuntime: 240
    }
}
