/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** STARsolo EmptyDrops_CR applied to a raw single-library gene by barcode matrix. */
final class StarSoloEmptyDrops {
    static final String DEFAULTS="3000,0.99,10,45000,90000,500,0.01,20000,0.01,10000";
    record Params(int expected,double percentile,double ratio,int start,int end,int minimum,
                  double fraction,int limit,double fdr,int simulations) {
        static Params parse(String value) throws IOException {
            String[] a=value.split(",",-1);
            if (a.length!=10) throw new IOException("Supply all ten --parameters in STARsolo order, separated by commas");
            var p=new Params(Integer.parseInt(a[0]),Double.parseDouble(a[1]),Double.parseDouble(a[2]),
                    Integer.parseInt(a[3]),Integer.parseInt(a[4]),Integer.parseInt(a[5]),Double.parseDouble(a[6]),
                    Integer.parseInt(a[7]),Double.parseDouble(a[8]),Integer.parseInt(a[9]));
            if (p.expected<1 || !(p.percentile>=0 && p.percentile<=1) || !(p.ratio>=1 && Double.isFinite(p.ratio))
                    || p.start<0 || p.end<=p.start || p.minimum<1 || !(p.fraction>=0 && p.fraction<=1)
                    || p.limit<1 || !(p.fdr>=0 && p.fdr<=1) || p.simulations<1)
                throw new IOException("Check EmptyDrops_CR thresholds, ambient rank bounds, FDR and simulations");
            return p;
        }
    }

    private StarSoloEmptyDrops() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("raw","parameters","mode","out"));
            return VariantScoreAnalysis.execute("starsolo-tools","emptydrops",opts,out,err,(dir,manifest,warnings)->{
                String settings=opts.getOrDefault("parameters",DEFAULTS);
                Params p=Params.parse(settings);
                String mode=opts.getOrDefault("mode","full");
                if (!Set.of("standalone","full").contains(mode))
                    throw new IOException("Select --mode full or standalone");
                manifest.put("mode",mode);
                var m=new StarSoloCountMatrix(Path.of(FollowupSupport.required(opts,"raw")).toAbsolutePath().normalize());
                manifest.put("parameters",settings);
                manifest.put("matrix_sha256",m.matrix.sha256());
                manifest.put("features_sha256",m.annotations.sha256());
                manifest.put("barcodes_sha256",m.labels.sha256());
                call(m,p,mode.equals("standalone"),dir,manifest,warnings);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See starsolo-tools --help.");
            return 2;
        }
    }

    private static void call(StarSoloCountMatrix m,Params p,boolean standalone,Path dir,Map<String,Object> manifest,
                             List<String> warnings) throws IOException {
        // The standalone loadRawMatrix loader leaves nCB at the last zero-based
        // index. Its full sorted totals still supply the knee and candidate median.
        int active=m.order.length-(standalone ? 1 : 0);
        int omitted=-1;
        if (active==0) throw new IOException("Standalone STAR would omit the only nonempty column. Use --mode full");
        if (standalone) {
            omitted=m.columns-1;
            while (m.totals[omitted]==0) omitted--;
            manifest.put("omitted_column",omitted+1);
            warnings.add("STANDALONE COMPATIBILITY. STAR omits the last nonempty barcode "+m.barcodes[omitted]
                    +" from cell selection. Its total still enters the sorted depth vector. "
                    +"Use --mode full to retain all nonempty columns.");
        }
        int robust=m.total((int)Math.min(active-1,Math.round(p.expected*(1-p.percentile))));
        int threshold=Math.max(1,(int)Math.round(robust/p.ratio));
        int simple=0;
        for (int c=0;c<m.columns;c++) if (c!=omitted && m.totals[c]>=threshold) simple++;
        int minimum=Math.max(p.minimum,(int)(p.fraction*m.total(simple/2)));
        if (standalone) {
            int k=0;
            while (m.cell(k)!=omitted) k++;
            System.arraycopy(m.order,k+1,m.order,k,active-k);
            Arrays.fill(m.detected,false);
            for (int rank=0;rank<active;rank++) {
                int c=m.cell(rank);
                for (int j=m.pointer[c];j<m.pointer[c+1];j++) m.detected[m.gene(j)]=true;
            }
        }
        int stop=Math.min(active,p.end);
        int candidates=0;
        int[] ambient=new int[m.genes];
        double[] profile=null;
        if (active<=p.start) {
            warnings.add("RANK FILTER ONLY. Too few nonempty barcodes for the ambient interval. "
                    +"No EmptyDrops tests ran. Supply the raw unfiltered matrix or review --parameters.");
        } else {
            for (int rank=p.start;rank<stop;rank++) {
                int c=m.cell(rank);
                for (int j=m.pointer[c];j<m.pointer[c+1];j++) {
                    int g=m.gene(j);
                    if (ambient[g]>Integer.MAX_VALUE-m.count(j)) throw new IOException("Ambient gene count overflow");
                    ambient[g]+=m.count(j);
                }
            }
            while (simple+candidates<active && candidates<p.limit && m.total(simple+candidates)>=minimum)
                candidates++;
            if (candidates==0) warnings.add("RANK FILTER ONLY. No barcode meets the candidate criteria. "
                    +"Review the UMI minimum and median fraction before interpreting this as a statistical call.");
            else {
                profile=StarSoloAmbient.estimate(ambient,m.detected,warnings);
                if (p.start<simple+candidates)
                    warnings.add("The ambient interval overlaps initial calls or candidates. Check the zero-based rank bounds.");
                if (candidates==p.limit && simple+candidates<active && m.total(simple+candidates)>=minimum)
                    warnings.add("Candidate cap reached. Review remaining above-minimum barcodes and tied UMI counts.");
            }
        }
        var tests=new StarSoloAmbient.Test[candidates];
        for (int j=0;j<candidates;j++)
            tests[j]=new StarSoloAmbient.Test(m.cell(simple+j),m.total(simple+j));
        StarSoloAmbient.evaluate(m,profile,tests,p.simulations);
        boolean[] keep=new boolean[m.columns];
        int extra=0;
        try (var calls=output(dir,"calls.tsv","barcode","column","rank","umis","call","log_probability",
                             "lower","p_value","adjusted_p","retained")) {
            for (int rank=0;rank<active;rank++) {
                int c=m.cell(rank);
                var test=rank>=simple && rank<simple+candidates ? tests[rank-simple] : null;
                boolean rescued=test!=null && test.adjusted<=p.fdr;
                if (rescued) extra++;
                keep[c]=rank<simple || rescued;
                String status=rank<simple ? "INITIAL" : rescued ? "RESCUED" : test==null ? "UNTESTED" : "REJECTED";
                calls.printRecord(m.barcodes[c],c+1,rank,m.totals[c],status,test==null ? "NA" : test.observed,
                        test==null ? "NA" : test.lower,test==null ? "NA" : test.p,
                        test==null ? "NA" : test.adjusted,keep[c]);
            }
            if (standalone) calls.printRecord(m.barcodes[omitted],omitted+1,"NA",m.totals[omitted],
                    "OMITTED_BY_STAR","NA","NA","NA","NA",false);
            for (int c=0;c<m.columns;c++) if (m.totals[c]==0)
                calls.printRecord(m.barcodes[c],c+1,"NA",0,"EMPTY","NA","NA","NA","NA",false);
        }
        if (profile!=null) try (var genes=output(dir,"ambient.tsv","row","detected","umis","probability")) {
            for (int g=0;g<m.genes;g++) genes.printRecord(g+1,m.detected[g],ambient[g],profile[g]);
        }
        try (var summary=output(dir,"summary.tsv","nonempty","robust","threshold","simple","minimum",
                               "candidates","rescued","retained","mode")) {
            summary.printRecord(active,robust,threshold,simple,minimum,candidates,extra,simple+extra,
                    candidates==0 ? "RANK_ONLY" : "EmptyDrops_CR");
        }
        manifest.put("initial",simple);
        manifest.put("tested",candidates);
        manifest.put("rescued",extra);
        m.write(dir.resolve("filtered"),keep);
    }
}
