version 1.1

task genomad {
    input {
        File contigs
        String sample
        Int threads = 12
        Int splits = 8
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        # Download a private copy of the database into the work dir and
        # delete it on exit (success or failure). The shared HPC copy
        # repeatedly lost its regular files, leaving only symlinks.
        trap 'rm -rf genomad_db_download' EXIT
        mkdir -p genomad_db_download
        genomad download-database genomad_db_download
        test -f genomad_db_download/genomad_db/version.txt
        genomad end-to-end \
          --cleanup \
          --threads ~{threads} \
          --splits ~{splits} \
          --verbose \
          "~{contigs}" \
          "~{sample}_genomad" \
          genomad_db_download/genomad_db
    >>>

    output {
        Array[File] results = glob("~{sample}_genomad/**/*")
    }

    runtime {
        container: "file://~{sif_dir}/genomad.sif"
        cpu: threads
        memory: "40G"
        disks: "local-disk 100 SSD"
        maxRetries: 2
        maxRuntime: 120
    }
}
