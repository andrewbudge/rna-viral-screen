version 1.1

# Translation of rvs.sh: fastp -> bbduk (rRNA depletion) -> bbnorm ->
#   rnaviralspades -> label/filter -> split into viroid-sized (150-450bp)
#   and large (>=500bp) candidates, search the viroid-sized candidates
#   with BLASTN, then search the large candidates against RVDB-prot and
#   UniRef50 (reciprocal) with DIAMOND blastx and classify them with
#   geNomad. All labelled contigs are also BLASTN-searched against the
#   RVDB complete-genomes database to assess genome completeness.
# (penguin assembly and the cd-hit-est SPAdes/penguin merge were dropped:
# rnaviralspades was more sensitive in testing, and cd-hit-est's
# longest-representative dedup discarded contigs that downstream
# per-contig classification would have called.)
#
# Each step is a task in tasks/<step>.wdl; this file only wires them
# together. Parameters not exposed as workflow inputs keep the exact
# values from rvs.sh as task-input defaults. Per-call stdout/stderr are
# captured by the engine (replacing the logs/ directory in rvs.sh).
#
# Clean reads are also remapped to the labelled contigs with Bowtie2 so
# per-contig coverage can be joined to the classification results, and
# recruited against the RVDB complete-genomes FASTA to detect trace-level
# viral fragments that may not assemble.
# TODO (commented only in rvs.sh; no commands, parameters or database
# paths to translate yet): remaining searches of >=500bp contigs vs
# full RVDB (nucl) and UniRef50, evidence-table aggregation and filtering.
import "tasks/bbduk.wdl" as bbduk_wdl
import "tasks/bowtie2.wdl" as bowtie2_wdl
import "tasks/complete_genomes_blastn.wdl" as complete_genomes_blastn_wdl
import "tasks/map_complete_genomes.wdl" as map_complete_genomes_wdl
import "tasks/bbnorm.wdl" as bbnorm_wdl
import "tasks/fastp.wdl" as fastp_wdl
import "tasks/filter_contigs.wdl" as filter_contigs_wdl
import "tasks/genomad.wdl" as genomad_wdl
import "tasks/label_and_filter.wdl" as label_and_filter_wdl
import "tasks/diamond_rvdb.wdl" as diamond_rvdb_wdl
import "tasks/diamond_uniref50.wdl" as diamond_uniref50_wdl
import "tasks/rnaviralspades.wdl" as rnaviralspades_wdl
import "tasks/report.wdl" as report_wdl
import "tasks/viroid_blastn.wdl" as viroid_blastn_wdl

workflow rvs_single {
    input {
        File read1
        File read2
        File rrna_ref
        String sample
        String host_type = "plant"
        String sif_dir = "containers"
        String genomad_db = "/home/abudge/Databases/genomad_db"
        String viroid_db = "/home/abudge/Databases/viroid/viroid_db"
        String diamond_db = "/home/abudge/Databases/rvdb/prot/U-RVDBv32.0-prot_unique.dmnd"
        String uniref50_db = "/home/abudge/Databases/uniref/uniref50.dmnd"
        String complete_genomes_db = "/home/abudge/Databases/rvdb/nuc/c_rvdb_complete_genomes_blast_db/c_rvdb_v32.1_complete_genomes"
        String complete_genomes_fasta = "/home/abudge/Databases/rvdb/nuc/c_rvdb_complete_genomes_blast_db/c_rvdb_v32.1_complete_genomes.fna"
        Int threads = 12
        Int diamond_max_target_seqs = 25
        Int fastp_min_length = 40
        Int bbduk_k = 31
        Int memory_gb = 8
        Int viroid_min_length = 150
        Int viroid_max_length = 450
        Int large_min_length = 500
    }

    call fastp_wdl.fastp as fastp { input:
        read1 = read1,
        read2 = read2,
        sample = sample,
        threads = threads,
        min_length = fastp_min_length,
        sif_dir = sif_dir,
    }

    call bbduk_wdl.bbduk as bbduk { input:
        read1 = fastp.read1_out,
        read2 = fastp.read2_out,
        rrna_ref = rrna_ref,
        sample = sample,
        kmer = bbduk_k,
        memory_gb = memory_gb,
        sif_dir = sif_dir,
    }

    call bbnorm_wdl.bbnorm as bbnorm { input:
        read1 = bbduk.read1_out,
        read2 = bbduk.read2_out,
        sample = sample,
        memory_gb = memory_gb,
        sif_dir = sif_dir,
    }

    call rnaviralspades_wdl.rnaviralspades as rnaviralspades { input:
        read1 = bbnorm.read1_out,
        read2 = bbnorm.read2_out,
        threads = threads,
        sif_dir = sif_dir,
    }

    call label_and_filter_wdl.label_and_filter as label_and_filter { input:
        spades_contigs = rnaviralspades.contigs,
        sample = sample,
        sif_dir = sif_dir,
    }

    call filter_contigs_wdl.filter_contigs as filter_contigs { input:
        candidates = label_and_filter.contigs,
        sample = sample,
        viroid_min_length = viroid_min_length,
        viroid_max_length = viroid_max_length,
        large_min_length = large_min_length,
        sif_dir = sif_dir,
    }

    call complete_genomes_blastn_wdl.complete_genomes_blastn as complete_genomes_blastn { input:
        contigs = label_and_filter.contigs,
        database = complete_genomes_db,
        sample = sample,
        threads = threads,
        sif_dir = sif_dir,
    }

    call map_complete_genomes_wdl.map_complete_genomes as map_complete_genomes { input:
        read1 = fastp.read1_out,
        read2 = fastp.read2_out,
        sample = sample,
        complete_genomes_fasta = complete_genomes_fasta,
        threads = threads,
        sif_dir = sif_dir,
    }

    call bowtie2_wdl.bowtie2 as bowtie2 { input:
        read1 = fastp.read1_out,
        read2 = fastp.read2_out,
        contigs = label_and_filter.contigs,
        sample = sample,
        threads = threads,
        memory_gb = memory_gb,
        sif_dir = sif_dir,
    }

    call viroid_blastn_wdl.viroid_blastn as viroid_blastn { input:
        viroid_candidate_contigs = filter_contigs.viroid_candidates,
        database = viroid_db,
        sample = sample,
        threads = threads,
        sif_dir = sif_dir,
    }

    call diamond_rvdb_wdl.diamond_rvdb as diamond_rvdb { input:
        contigs = filter_contigs.large_candidates,
        diamond_db = diamond_db,
        sample = sample,
        max_target_seqs = diamond_max_target_seqs,
        threads = threads,
        sif_dir = sif_dir,
    }

    call diamond_uniref50_wdl.diamond_uniref50 as diamond_uniref50 { input:
        contigs = filter_contigs.large_candidates,
        uniref50_db = uniref50_db,
        sample = sample,
        threads = threads,
        sif_dir = sif_dir,
    }

    call genomad_wdl.genomad as genomad { input:
        contigs = filter_contigs.large_candidates,
        database = genomad_db,
        sample = sample,
        sif_dir = sif_dir,
    }

    call report_wdl.report as report { input:
        sample = sample,
        fastp_json = fastp.json,
        bbduk_stats = bbduk.stats,
        spades_contigs = rnaviralspades.contigs,
        viroid_candidates = filter_contigs.viroid_candidates,
        large_candidates = filter_contigs.large_candidates,
        viroid_hits = viroid_blastn.hits,
        complete_genomes_hits = complete_genomes_blastn.hits,
        rvdb_hits = diamond_rvdb.hits,
        uniref50_hits = diamond_uniref50.hits,
        coverage = bowtie2.coverage,
        host_type = host_type,
        recruit_idxstats = map_complete_genomes.idxstats,
        recruit_coverage = map_complete_genomes.coverage,
        genomad_results = genomad.results,
        sif_dir = sif_dir,
    }

    output {
        File evidence_xlsx = report.xlsx
        File fastp_r1 = fastp.read1_out
        File fastp_r2 = fastp.read2_out
        File fastp_json = fastp.json
        File fastp_html = fastp.html
        File bbduk_r1 = bbduk.read1_out
        File bbduk_r2 = bbduk.read2_out
        File bbduk_stats = bbduk.stats
        File bbnorm_r1 = bbnorm.read1_out
        File bbnorm_r2 = bbnorm.read2_out
        File spades_contigs = rnaviralspades.contigs
        File labelled_contigs = label_and_filter.contigs
        File viroid_candidates = filter_contigs.viroid_candidates
        File large_candidates = filter_contigs.large_candidates
        File viroid_blastn_hits = viroid_blastn.hits
        File complete_genomes_blastn_hits = complete_genomes_blastn.hits
        File rvdb_prot_hits = diamond_rvdb.hits
        File uniref50_hits = diamond_uniref50.hits
        Array[File] genomad_results = genomad.results
        File bowtie2_bam = bowtie2.bam
        File bowtie2_bai = bowtie2.bai
        File bowtie2_coverage = bowtie2.coverage
        File complete_genome_read_bam = map_complete_genomes.bam
        File complete_genome_read_bai = map_complete_genomes.bai
        File complete_genome_read_idxstats = map_complete_genomes.idxstats
        File complete_genome_read_coverage = map_complete_genomes.coverage
        File complete_genome_read_flagstat = map_complete_genomes.flagstat
    }
}
