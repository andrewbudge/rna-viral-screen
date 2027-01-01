version 1.1

task map_complete_genomes {
    input {
        File read1
        File read2
        String sample
        # Prefix of a prebuilt bowtie2 index of complete_genomes_fasta
        # (build once: apptainer exec <sif_dir>/align.sif bowtie2-build
        # --threads <n> <ref.fasta> <index prefix>).
        String complete_genomes_index
        Int threads = 12
        Int memory_gb = 16
        String preset = "--very-sensitive-local"
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        if [ ! -e "~{complete_genomes_index}.1.bt2" ] && [ ! -e "~{complete_genomes_index}.1.bt2l" ]; then
            echo "bowtie2 index not found at prefix: ~{complete_genomes_index}" >&2
            echo "build it once with: apptainer exec ~{sif_dir}/align.sif bowtie2-build --threads ~{threads} <ref.fasta> ~{complete_genomes_index}" >&2
            exit 1
        fi
        bowtie2 ~{preset} -p ~{threads} -x "~{complete_genomes_index}" \
          -1 "~{read1}" -2 "~{read2}" \
          | samtools sort -@ ~{threads} -o "~{sample}_complete_genomes.bam" -
        samtools index "~{sample}_complete_genomes.bam"
        samtools idxstats "~{sample}_complete_genomes.bam" > "~{sample}_complete_genomes_idxstats.tsv"
        samtools coverage "~{sample}_complete_genomes.bam" > "~{sample}_complete_genomes_coverage.tsv"
        samtools flagstat "~{sample}_complete_genomes.bam" > "~{sample}_complete_genomes_flagstat.txt"
    >>>

    output {
        File bam = "~{sample}_complete_genomes.bam"
        File bai = "~{sample}_complete_genomes.bam.bai"
        File idxstats = "~{sample}_complete_genomes_idxstats.tsv"
        File coverage = "~{sample}_complete_genomes_coverage.tsv"
        File flagstat = "~{sample}_complete_genomes_flagstat.txt"
    }

    runtime {
        container: "file://~{sif_dir}/align.sif"
        cpu: threads
        memory: "~{memory_gb}G"
        disks: "local-disk 200 SSD"
        maxRetries: 2
        maxRuntime: 480
    }
}
