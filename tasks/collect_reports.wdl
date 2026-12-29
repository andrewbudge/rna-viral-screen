version 1.2

task collect_reports {
    input {
        Array[File] xlsx_files
        Array[String] samples
        String sif_dir = "containers"
    }

    command <<<
        set -euo pipefail
        mkdir reports
        printf '%s\n' ~{sep(' ', samples)} > reports/samples.txt
        for f in ~{sep(' ', xlsx_files)}; do
          cp "$f" reports/
        done
        ls -lh reports/
    >>>

    output {
        Directory reports_dir = "reports"
    }

    requirements {
        container: "file://~{sif_dir}/report.sif"
        cpu: 1
        memory: "2G"
        disks: "local-disk 10 SSD"
        maxRetries: 2
    }

    hints {
        maxRuntime: 30
    }
}
