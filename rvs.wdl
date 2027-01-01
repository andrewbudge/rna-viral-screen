version 1.2

# Unified entry point.
# - Multi-sample (default): pass `samplesheet` (TSV with header
#   sample_name / raw_fwd_reads / raw_rev_reads); the single-sample
#   workflow is scattered over its rows.
# - Single sample: omit `samplesheet` and pass read1/read2/sample;
#   only that sample runs (outputs are still length-1 arrays).
# Either way the headline output is `reports_dir`, a Directory holding
# one <sample>_evidence.xlsx per sample plus samples.txt.
import "rvs_single.wdl" as rvs_single_wdl
import "tasks/collect_reports.wdl" as collect_reports_wdl
import "tasks/parse_samplesheet.wdl" as parse_samplesheet_wdl

workflow rvs {
    input {
        File? samplesheet
        File? read1
        File? read2
        String? sample
        File rrna_ref
        String host_type = "plant"
        String sif_dir = "containers"
        String genomad_db
        String viroid_db
        String diamond_db
        String uniref50_db
        String complete_genomes_db
        String complete_genomes_fasta
        String complete_genomes_index
        String rvdb_prot_fasta
        String uniref50_fasta
        Int threads = 12
        Int diamond_max_target_seqs = 25
        Int fastp_min_length = 40
        Int bbduk_k = 31
        Int memory_gb = 8
        Int bbnorm_memory_gb = 32
        Int viroid_min_length = 150
        Int viroid_max_length = 450
        Int large_min_length = 500
    }

    if (defined(samplesheet)) {
        call parse_samplesheet_wdl.parse_samplesheet as parse {
            samplesheet = select_first([samplesheet]),
            sif_dir = sif_dir,
        }

        scatter (i in range(length(parse.sample_names))) {
            call rvs_single_wdl.rvs_single as multi_run {
                read1 = parse.read1_paths[i],
                read2 = parse.read2_paths[i],
                sample = parse.sample_names[i],
                rrna_ref = rrna_ref,
                host_type = host_type,
            sif_dir = sif_dir,
                genomad_db = genomad_db,
                viroid_db = viroid_db,
                diamond_db = diamond_db,
                uniref50_db = uniref50_db,
                complete_genomes_db = complete_genomes_db,
                complete_genomes_fasta = complete_genomes_fasta,
                complete_genomes_index = complete_genomes_index,
                rvdb_prot_fasta = rvdb_prot_fasta,
                uniref50_fasta = uniref50_fasta,
                threads = threads,
                diamond_max_target_seqs = diamond_max_target_seqs,
                fastp_min_length = fastp_min_length,
                bbduk_k = bbduk_k,
                memory_gb = memory_gb,
                bbnorm_memory_gb = bbnorm_memory_gb,
                viroid_min_length = viroid_min_length,
                viroid_max_length = viroid_max_length,
                large_min_length = large_min_length,
            }
        }

        call collect_reports_wdl.collect_reports as collect_multi {
            xlsx_files = multi_run.evidence_xlsx,
            samples = parse.sample_names,
            sif_dir = sif_dir,
        }
    }

    if (!defined(samplesheet)) {
        call rvs_single_wdl.rvs_single as single_run {
            read1 = select_first([read1]),
            read2 = select_first([read2]),
            sample = select_first([sample]),
            rrna_ref = rrna_ref,
            host_type = host_type,
            sif_dir = sif_dir,
            genomad_db = genomad_db,
            viroid_db = viroid_db,
            diamond_db = diamond_db,
            uniref50_db = uniref50_db,
            complete_genomes_db = complete_genomes_db,
            complete_genomes_fasta = complete_genomes_fasta,
            complete_genomes_index = complete_genomes_index,
            rvdb_prot_fasta = rvdb_prot_fasta,
            uniref50_fasta = uniref50_fasta,
            threads = threads,
            diamond_max_target_seqs = diamond_max_target_seqs,
            fastp_min_length = fastp_min_length,
            bbduk_k = bbduk_k,
            memory_gb = memory_gb,
            bbnorm_memory_gb = bbnorm_memory_gb,
            viroid_min_length = viroid_min_length,
            viroid_max_length = viroid_max_length,
            large_min_length = large_min_length,
        }

        call collect_reports_wdl.collect_reports as collect_single {
            xlsx_files = [single_run.evidence_xlsx],
            samples = [select_first([sample])],
            sif_dir = sif_dir,
        }
    }

    output {
        Directory reports_dir = select_first([collect_multi.reports_dir, collect_single.reports_dir])
        Array[String] samples = select_first([parse.sample_names, select_all([sample])])
        Array[File] evidence_xlsx = flatten([select_first([multi_run.evidence_xlsx, []]), select_all([single_run.evidence_xlsx])])
        Array[File] spades_contigs = flatten([select_first([multi_run.spades_contigs, []]), select_all([single_run.spades_contigs])])
        Array[File] bowtie2_coverage = flatten([select_first([multi_run.bowtie2_coverage, []]), select_all([single_run.bowtie2_coverage])])
        Array[File] complete_genome_read_coverage = flatten([select_first([multi_run.complete_genome_read_coverage, []]), select_all([single_run.complete_genome_read_coverage])])
        Array[File] complete_genomes_blastn_hits = flatten([select_first([multi_run.complete_genomes_blastn_hits, []]), select_all([single_run.complete_genomes_blastn_hits])])
    }
}
