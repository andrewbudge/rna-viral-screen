version 1.1

task parse_samplesheet {
    input {
        File samplesheet
        File script = "/home/abudge/Code/rvs/scripts/parse_samplesheet.py"
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        python3 "~{script}" "~{samplesheet}"
    >>>

    output {
        Array[String] sample_names = read_lines("sample_names.txt")
        Array[String] read1_paths = read_lines("fwd_reads.txt")
        Array[String] read2_paths = read_lines("rev_reads.txt")
    }

    runtime {
        container: "~{sif_dir}/report.sif"
        cpu: 1
        memory: "2G"
        disks: "local-disk 2 SSD"
        maxRetries: 0
        maxRuntime: 10
    }
}
