/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.RetentionRegression.*;

final class RetentionQtlCli {
    private RetentionQtlCli() {}

    static final String HELP="""
            study-stats retention-qtl --source siri|pairs|zenodo --input FILE --out NEW
              P193 intron retention in one tissue. See docs/literature/retention-qtl.md.
              siri takes intron.PI.txt --samples samples.tsv --measure junction|body --indels BED
                --genotypes TSV [--covariates TSV]. Match at least 70 genotyped donors by ID.
                Genotypes start with chrom pos id ref alt followed by donor columns (0, 1, 2 or NA).
              pairs takes pi and snp columns for one already selected variant. No filtering.
              zenodo reads one P193 tissue .tar.gz directly. Review rejected.tsv and partial leads.
              Inspect WARNINGS.md. Keep donor data private. This is distinct from isoform ratio QTLs.
            """;

    static void run(Pin pin,Path dir,Map<String,String> opts,Map<String,Object> log,List<String> warnings) throws IOException {
        String source=FollowupSupport.required(opts,"source");
        log.put("source",source);
        if (!source.equals("siri")) {
            for (String key:List.of("genotypes","samples","measure","indels","covariates"))
                if (opts.containsKey(key)) throw new IOException("--"+key+" applies only to --source siri");
        }
        switch (source) {
            case "pairs" -> pairs(pin,dir,log,warnings);
            case "siri" -> scan(pin,dir,opts,log,warnings);
            case "zenodo" -> RetentionLeads.zenodo(pin,dir,log,warnings);
            default -> throw new IOException("Choose --source siri, pairs or zenodo");
        }
    }

    private static double dosage(String call) throws IOException {
        return switch (call) {
            case "0" -> 0;
            case "1" -> 1;
            case "2" -> 2;
            case "NA" -> Double.NaN;
            default -> throw new IOException("Require diploid ALT counts 0, 1, 2 or NA");
        };
    }

    private static Object value(double x) { return Double.isFinite(x)?x:"NA"; }

    private static void pairs(Pin pin,Path dir,Map<String,Object> log,List<String> warnings) throws IOException {
        var y=new ArrayList<Double>();
        var g=new ArrayList<Double>();
        try (var table=open(pin.path(),"pi","snp")) {
            for (var row:table) {
                String s=field(row,"pi");
                double pi=s.equals("NA")?Double.NaN:number(s,"pi");
                if (pi<0 || pi>1) throw new IOException("PI fractions must be between zero and one");
                y.add(pi); g.add(dosage(field(row,"snp")));
            }
        }
        if (y.isEmpty()) throw new IOException("No PI and genotype rows");
        var fit=fit(y.stream().mapToDouble(Double::doubleValue).toArray(),
                    g.stream().mapToDouble(Double::doubleValue).toArray(),null);
        log.put("rows",y.size());log.put("complete",fit.n());
        try (var w=output(dir,"fits.tsv","n","df","beta","se","t","p","log_p","status")) {
            w.printRecord(fit.n(),fit.df(),value(fit.beta()),value(fit.se()),value(fit.t()),
                          value(fit.p()),value(fit.logP()),fit.status());
        }
        if (!fit.status().equals("ok")) warnings.add("No usable association. Review "+fit.status()+" in fits.tsv.");
        warnings.add("Single supplied variant only. Complete cases of raw pi on snp with intercept. No tissue, coverage or MAF filters.");
    }

    private static void scan(Pin pin,Path dir,Map<String,String> opts,Map<String,Object> log,List<String> warnings) throws IOException {
        var tissue=new RetentionTissue(pin,dir,opts,log,warnings);
        var genotypes=input(opts,"genotypes");
        var seenContigs=new HashSet<String>();
        var variantIds=new HashSet<String>();
        int variants=0,low=0;
        long tests=0,failed=0,adjustedFailed=0;
        try (var table=open(genotypes.path(),"chrom","pos","id","ref","alt");
             var fits=output(dir,"fits.tsv","intron","variant","chrom","pos","ref","alt","maf","n","df","beta","se","t",
                        "p","log_p","status","adj_n","adj_df","adj_beta","adj_se","adj_t","adj_p","adj_log_p","adj_status");
             var leads=RetentionLeads.openLeads(dir)) {
            var header=table.getHeaderNames();
            if (!header.subList(0,5).equals(List.of("chrom","pos","id","ref","alt"))
                    || header.size()!=5+tissue.names.size() || !new HashSet<>(header.subList(5,header.size())).containsAll(tissue.names))
                throw new IOException("Require chrom pos id ref alt then all donor IDs, each once");
            int[] order=tissue.names.stream().mapToInt(header::indexOf).toArray();
            double[] g=new double[order.length];
            int last=0;
            String previous=null;
            for (var row:table) {
                variants++;
                String chr=field(row,"chrom"),id=field(row,"id"),ref=field(row,"ref"),alt=field(row,"alt");
                int pos=positive(field(row,"pos"),"pos");
                if (!ref.matches("[ACGT]") || !alt.matches("[ACGT]") || ref.equals(alt))
                    throw new IOException("Supply biallelic SNVs only, distinct uppercase REF/ALT at "+id);
                if (!chr.equals(previous)) {
                    if (!seenContigs.add(chr)) throw new IOException("Keep one sorted block per chromosome");
                    previous=chr; last=0;
                }
                if (pos<last) throw new IOException("Sort the genotype positions within each chromosome");
                last=pos;
                if (!variantIds.add(id)) throw new IOException("Repeated variant ID "+id+" at "+chr+":"+pos);
                long altCount=0,calls=0;
                for (int i=0;i<g.length;i++) {
                    g[i]=dosage(row.get(order[i]));
                    if (!Double.isNaN(g[i])) {
                        calls++;
                        altCount+=(int)g[i];
                    }
                }
                long minor=Math.min(altCount,2*calls-altCount);
                if (calls==0 || minor*10<calls) { low++; continue; }
                double maf=(double)minor/(2*calls);
                for (var group:tissue.near(chr,pos)) for (var event:group) {
                    var lead=event.lead();
                    var a=fit(event.response(),g,null);
                    var b=tissue.cov==null?null:fit(event.response(),g,tissue.cov);
                    tests++;
                    if (a.status().equals("ok")) lead.observe(id,pos,a.p(),a.logP(),maf);
                    else { failed++; lead.rejected++; }
                    if (b!=null && !b.status().equals("ok")) adjustedFailed++;
                    fits.printRecord(lead.id,id,chr,pos,ref,alt,maf,a.n(),a.df(),value(a.beta()),value(a.se()),
                            value(a.t()),value(a.p()),value(a.logP()),a.status(),b==null?"NA":b.n(),b==null?"NA":b.df(),
                            b==null?"NA":value(b.beta()),b==null?"NA":value(b.se()),b==null?"NA":value(b.t()),
                            b==null?"NA":value(b.p()),b==null?"NA":value(b.logP()),b==null?"not_requested":b.status());
                }
            }
            if (Collections.disjoint(tissue.contigs,seenContigs)) throw new IOException("No shared genotype and SIRI contigs. Verify donor files, names and assembly");
            if (!seenContigs.containsAll(tissue.contigs)) warnings.add("Some SIRI contigs have no genotype rows. Check leads.tsv for untested introns.");
            for (var event:tissue.passing) event.lead().write(leads);
        }
        genotypes.check();
        log.put("genotypes_sha256",genotypes.sha256());log.put("variants",variants);log.put("no_calls_or_low_maf",low);
        log.put("pairs",tests);log.put("unavailable_primary",failed);log.put("unavailable_adjusted",adjustedFailed);
        warnings.add("One tissue. Review filter.tsv and leads.tsv. Used raw PI, MAF across called tissue donors, and a 400 kb exact midpoint window. "+
                "Check the selected PI measure and indel annotations. The paper does not specify every convention.");
        if (low>0) warnings.add(low+" variants had no calls or MAF below 5%.");
        if (tests==failed) warnings.add("No usable associations. Check event coverage, chromosome names, genotypes and fit status.");
        if (failed+adjustedFailed>0) warnings.add("Review fits.tsv for "+failed+" unavailable primary tests and "+adjustedFailed+
                " unavailable adjusted tests. Rank, missingness or perfect fits can prevent estimation.");
        if (tissue.cov!=null) warnings.add("Adjusted sensitivity uses supplied numeric covariates. Leads use the primary unadjusted fit. Check each sample count.");
    }
}
