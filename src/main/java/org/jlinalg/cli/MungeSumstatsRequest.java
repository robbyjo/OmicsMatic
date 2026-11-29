/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit unchanged original GWAS QC request; settings are not author guesses. */
final class MungeSumstatsRequest {
    private MungeSumstatsRequest() { }
    static final Set<String> OPTIONS=Set.of("convert_small_p","convert_large_p","convert_neg_p","compute_z","force_new_z","compute_n","convert_n_int","impute_beta","es_is_beta","impute_se","analysis_trait","ignore_multi_trait","INFO_filter","FRQ_filter","pos_se","effect_columns_nonzero","N_std","N_dropNA","chr_style","rmv_chr","on_ref_genome","infer_eff_direction","strand_ambig_filter","allele_flip_check","allele_flip_drop","allele_flip_z","allele_flip_frq","bi_allelic_filter","flip_frq_as_biallelic","snp_ids_are_rs_ids","remove_multi_rs_snp","frq_is_maf","indels","drop_indels","check_dups","sort_coordinates");
    static Path path(Object x)throws IOException {String value=text(x);Path p=Path.of(value);if(value.isBlank()||!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute MungeSumstats path required");return p;}
    static Map<?,?> read(Path p)throws IOException {var d=object(json(p,4_194_304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","summary_statistics_file","ref_genome","convert_ref_genome","dbSNP","format_arguments","random_seed","maximum_rows","maximum_numeric_bytes","process_limits");integer(d.get("schema_version"),1,1);
        if(!"FORMAT_SUMSTATS".equals(text(d.get("operation"))))throw new IOException("Explicit FORMAT_SUMSTATS operation required");
        if(!"1.10.1".equals(text(d.get("edition"))))throw new NextflowProcess.Unavailable("Unqualified MungeSumstats edition; export setup and skip dependent analysis");
        MiloRequest.unixFile(d.get("runtime_binding"));MiloRequest.unixFile(d.get("summary_statistics_file"));
        if(!Set.of("GRCh37","GRCh38").contains(text(d.get("ref_genome"))))throw new IOException("Explicit GRCh37/GRCh38 reference required; no genome-build inference");
        if(d.get("convert_ref_genome")!=null&&!Set.of("GRCh37","GRCh38").contains(text(d.get("convert_ref_genome"))))throw new IOException("Explicit target build or null required");
        long db=integer(d.get("dbSNP"),144,155);if(db!=144&&db!=155)throw new NextflowProcess.Unavailable("Unqualified dbSNP edition; supply the qualified original references or skip dependent analysis");
        var options=object(d.get("format_arguments"));if(!OPTIONS.containsAll(options.keySet()))throw new NextflowProcess.Unavailable("Unqualified formatting argument; custom mapping, indexing/VCF output and network chain sources need separate qualification");
        integer(d.get("random_seed"),0,Integer.MAX_VALUE);integer(d.get("maximum_rows"),1,100_000_000);integer(d.get("maximum_numeric_bytes"),8,2_000_000_000);limits(d);
    }
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {return CellTypistRequest.limits(d);}
}
