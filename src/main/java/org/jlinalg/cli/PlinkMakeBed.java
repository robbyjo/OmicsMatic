/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.*;

/** Native PLINK 2 --make-bed for autosomal GT or explicitly selected dosages. */
final class PlinkMakeBed {
    private PlinkMakeBed() {}

    static final Set<String> ALLOWED = Set.of("task","engine","vcf","vcfs","genome-build","out","options-file",
            "keep","sample-id","variant-id","half-call","min-dp","max-dp","min-gq","sites","pass-only",
            "duplicate-ids","duplicate-positions","dosage","hard-call-threshold","bgen","sample","ref-mode");
    static final String HELP = """
        plink-tools --task make-bed --vcf FILE --genome-build GRCh37|GRCh38 --out NEW
          Or use --vcfs PATHS.txt for sorted GT shards with identical sample order.
          For dosages, choose --vcf FILE --dosage DS|GP or replace --vcf FILE with
          --bgen FILE --ref-mode ref-first|ref-last [--sample OXFORD.sample].
          [--hard-call-threshold 0.1] Distance from nearest integer in [0,0.5).
          Dosage imports keep named diploid biallelic autosomal sites in sorted order.
          They support --keep and --duplicate-positions. Oxford IDs are preserved.
          BED loses uncertainty and phase. Review docs/literature/plink-hard-calls.md.
          The remaining filters apply to GT import only.
          [--engine native] [--keep IIDS.txt] [--sample-id iid|double-id]
          [--variant-id keep|missing|all] [--half-call error|missing|reference|haploid]
          [--min-dp N] [--max-dp N] [--min-gq N] [--pass-only true|false]
          [--sites strict|biallelic|snps|nonpalindromic]
          [--duplicate-ids error|exclude-all] [--duplicate-positions keep|exclude-all]
        Default VCF mode imports sorted human autosomal biallelic diploid GT. No DS/GP inference.
        Default strict rejects unsupported sites. Other site modes filter explicitly.
        Use panel.bed/bim/fam with --bfile NEW/panel. Check sites.tsv.gz, the sample
        rosters and WARNINGS.md. Keep private. See docs/literature/plink-make-bed.md.
        """;

    record Settings(String build, String sites, boolean passOnly, String ids, boolean doubleId,
                    boolean dropIds, boolean dropPositions, PlinkImportCalls calls) {}

    private static String option(Map<String,String> opts,String key,String... values) {
        String value=opts.getOrDefault(key,values[0]);
        if (!List.of(values).contains(value))
            throw new IllegalArgumentException("Use --"+key+" "+String.join("|",values));
        return value;
    }

    private static int threshold(Map<String,String> opts,String key) {
        return opts.containsKey(key) ? integer(opts,key,0,0,Integer.MAX_VALUE) : -1;
    }

    private static Settings settings(Map<String,String> opts) {
        option(opts,"engine","native");
        required(opts,"genome-build");
        return new Settings(option(opts,"genome-build","GRCh37","GRCh38"),
                option(opts,"sites","strict","biallelic","snps","nonpalindromic"),
                bool(opts,"pass-only",false),option(opts,"variant-id","keep","missing","all"),
                option(opts,"sample-id","iid","double-id").equals("double-id"),
                option(opts,"duplicate-ids","error","exclude-all").equals("exclude-all"),
                option(opts,"duplicate-positions","keep","exclude-all").equals("exclude-all"),
                new PlinkImportCalls(option(opts,"half-call","error","missing","reference","haploid"),
                        threshold(opts,"min-dp"),threshold(opts,"max-dp"),threshold(opts,"min-gq")));
    }

    private static List<Pin> inputs(Map<String,String> opts,Map<String,Pin> pins) throws IOException {
        if (opts.containsKey("vcf")==opts.containsKey("vcfs"))
            throw new IOException("Supply either --vcf or --vcfs");
        if (opts.containsKey("vcf")) {
            Pin p=AnalysisFileSupport.input(opts,"vcf");
            pins.put("vcf",p);
            return List.of(p);
        }
        Pin list=AnalysisFileSupport.input(opts,"vcfs");
        pins.put("vcfs",list);
        Set<Path> seen=new HashSet<>();
        var inputs=new ArrayList<Pin>();
        try (var reader=textReader(list.path())) {
            for (String s;(s=reader.readLine())!=null;) {
                if (s.isBlank() || !s.equals(s.strip()))
                    throw new IOException("Use one unpadded file path per line in --vcfs");
                Pin p=Pin.read(list.path().resolveSibling(s).normalize());
                if (!seen.add(p.path().toRealPath())) throw new IOException("Repeated VCF path in --vcfs");
                inputs.add(p);
                pins.put("shard_"+inputs.size(),p);
            }
        }
        if (inputs.isEmpty()) throw new IOException("Supply an ordered list of VCF files");
        return inputs;
    }

    static int run(PlinkToolsCli.Parsed parsed,PrintStream out,PrintStream err) {
        var opts=parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","make-bed",opts,out,err,(dir,meta,warnings)->{
            PlinkToolsCli.validateOptions(opts,ALLOWED);
            Settings cfg=settings(opts);
            if (parsed.recipeSha256()!=null) meta.put("options_file_sha256",parsed.recipeSha256());
            var pins=new LinkedHashMap<String,Pin>();
            boolean dosage=PlinkHardCalls.validate(opts);
            List<Pin> inputs;
            if (opts.containsKey("bgen")) {
                Pin bgen=AnalysisFileSupport.input(opts,"bgen");
                pins.put("bgen",bgen);
                if (opts.containsKey("sample")) pins.put("sample",AnalysisFileSupport.input(opts,"sample"));
                inputs=List.of(bgen);
            } else inputs=inputs(opts,pins);
            Set<String> keep=null;
            if (opts.containsKey("keep")) {
                Pin p=AnalysisFileSupport.input(opts,"keep");
                pins.put("keep",p);
                keep=new HashSet<>();
                try (var reader=textReader(p.path())) {
                    for (String s;(s=reader.readLine())!=null;)
                        if (!PlinkImportVcf.validId(s) || !keep.add(s))
                            throw new IOException("Use one unique IID per line in --keep without a header");
                }
                if (keep.isEmpty()) throw new IOException("Supply a nonempty IID list in --keep");
            }
            var hashes=new LinkedHashMap<String,String>();
            pins.forEach((name,pin)->hashes.put(name,pin.sha256()));
            meta.put("input_sha256",hashes);
            meta.put("engine","native");
            meta.put("genome_build",cfg.build());
            meta.put("sites",dosage?"named-autosomal-biallelic":cfg.sites());
            meta.put("variant_id",cfg.ids());
            meta.put("sample_id",pins.containsKey("sample")?"oxford":cfg.doubleId()?"double-id":"iid");
            meta.put("half_call",opts.getOrDefault("half-call","error"));
            meta.put("pass_only",cfg.passOnly());
            meta.put("duplicate_ids",opts.getOrDefault("duplicate-ids","error"));
            meta.put("duplicate_positions",opts.getOrDefault("duplicate-positions","keep"));
            for (String key:List.of("min-dp","max-dp","min-gq"))
                if (opts.containsKey(key)) meta.put(key.replace('-','_'),threshold(opts,key));

            var vcf=new PlinkImportVcf(cfg,dir,keep);
            try (var panel=new PlinkImportPanel(dir,cfg)) {
                if (dosage) PlinkHardCalls.read(opts,pins,vcf,panel,meta,warnings);
                else for (int i=0;i<inputs.size();i++) vcf.read(inputs.get(i).path(),i+1,panel);
                panel.finish(vcf.samples(),meta,warnings);
            }
            for (Pin p:pins.values()) p.check();
            try (var bed=PlinkBedDataset.open(dir.resolve("panel"),Set.of())) {
                if (bed.samples().size()!=vcf.samples() || bed.variantCount()!=((Number)meta.get("variants")).longValue())
                    throw new IOException("Output dimensions disagree with the admitted panel");
                bed.readPackedRow(bed.variantCount()-1);
            }
            if (!dosage) vcf.report(meta,warnings);
            warnings.add("Keep these genotypes and identifiers private. Only hard calls are retained. BIM A1 is ALT and A2 is REF."
                    +" Verify the build and allele orientation before combining panels.");
            warnings.add("FAM uses unknown parents, sex and phenotype. All samples are treated as founders."
                    +" Check the QC and PCA rosters before using them. Confirm ancestry and relatedness separately.");
        });
    }
}
