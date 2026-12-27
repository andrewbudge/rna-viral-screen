version 1.1

task report {
    input {
        String sample
        File fastp_json
        File bbduk_stats
        File spades_contigs
        File viroid_candidates
        File large_candidates
        File viroid_hits
        File complete_genomes_hits
        File rvdb_hits
        File uniref50_hits
        File coverage
        String host_type = "plant"
        File recruit_idxstats
        File recruit_coverage
        Array[File] genomad_results
        File fetch_headers_script = "/home/abudge/Code/rvs/scripts/fetch_headers.py"
        File report_script = "/home/abudge/Code/rvs/scripts/report.py"
        File viral_uniref_ids = "/home/abudge/Code/rvs/scripts/uniref50_viral_ids.txt"
        String rvdb_prot_fasta = "/home/abudge/Databases/rvdb/prot/U-RVDBv32.0-prot_unique.fasta"
        String uniref50_fasta = "/home/abudge/Databases/uniref/uniref50.fasta.gz"
        String complete_genomes_fasta = "/home/abudge/Databases/rvdb/nuc/c_rvdb_complete_genomes_blast_db/c_rvdb_v32.1_complete_genomes.fna"
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        python3 "~{fetch_headers_script}" \
          --rvdb-hits "~{rvdb_hits}" \
          --uniref-hits "~{uniref50_hits}" \
          --rvdb-fasta "~{rvdb_prot_fasta}" \
          --uniref-fasta "~{uniref50_fasta}" \
          --recruit-idxstats "~{recruit_idxstats}" \
          --complete-fasta "~{complete_genomes_fasta}" \
          --out-rvdb rvdb_headers.tsv \
          --out-uniref uniref_headers.tsv \
          --out-recruit recruit_headers.tsv
        python3 "~{report_script}" \
          --sample "~{sample}" \
          --fastp "~{fastp_json}" \
          --bbduk "~{bbduk_stats}" \
          --spades "~{spades_contigs}" \
          --viroid-cands "~{viroid_candidates}" \
          --large-cands "~{large_candidates}" \
          --viroid-hits "~{viroid_hits}" \
          --complete-hits "~{complete_genomes_hits}" \
          --rvdb "~{rvdb_hits}" \
          --uniref "~{uniref50_hits}" \
          --coverage "~{coverage}" \
          --genomad-files ~{sep(' ', genomad_results)} \
          --viral-uniref "~{viral_uniref_ids}" \
          --rvdb-headers rvdb_headers.tsv \
          --uniref-headers uniref_headers.tsv \
          --recruit-idxstats "~{recruit_idxstats}" \
          --recruit-coverage "~{recruit_coverage}" \
          --recruit-headers recruit_headers.tsv \
          --host-type "~{host_type}" \
          --out "~{sample}_evidence.xlsx"
    >>>

    output {
        File xlsx = "~{sample}_evidence.xlsx"
    }

    runtime {
        container: "~{sif_dir}/report.sif"
        cpu: 2
        memory: "8G"
        disks: "local-disk 20 SSD"
        maxRetries: 2
        maxRuntime: 120
    }
}
