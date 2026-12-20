/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class CentrimoSites {
    private CentrimoSites() {}
    private static final Set<String> OPTIONS = Set.of("sites","control-sites","counts","total-sites",
            "control-total-sites","sequence-length","motif-width","motif-count","min-score","flip",
            "local","min-region","max-region","evalue","out");
    private static final String[] COLUMNS = {"rank","center","bin_width","total_width","sites_in_bin",
            "total_sites","p_success","log_pvalue","log_adj_pvalue","log_evalue",
            "control_sites_in_bin","control_total","log_control_adj_pvalue","log_fisher_adj_pvalue"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("centrimo enrich-sites (--sites SITES.tsv [--control-sites CTRL.tsv] | --counts BINS.tsv --total-sites N [--control-total-sites N]) --sequence-length L --motif-width W [--motif-count M] --out NEW");
            out.println("Fixed-score observed sites. Options --min-score 5 --flip false --local false --min-region N --max-region N --evalue 10. See docs/literature/centrimo/NATIVE.md.");
            return 0;
        }
        try {
            Map<String,String> opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("CentriMo","enrich-sites",opts,out,err,
                    (dir,manifest,warnings)->analyze(opts,dir,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See centrimo enrich-sites --help.");
            return 2;
        }
    }

    private static int integer(Map<String,String> opts,String key,int fallback,int minimum)throws IOException {
        int v=opts.containsKey(key)?Integer.parseInt(opts.get(key)):fallback;
        if (v<minimum) throw new IOException("Invalid or missing --"+key);
        return v;
    }
    private static boolean flag(Map<String,String> opts,String key)throws IOException {
        String value=opts.getOrDefault(key,"false");
        if (!value.equals("true")&&!value.equals("false")) throw new IOException("--"+key+" must be true or false");
        return value.equals("true");
    }
    private static Path input(Map<String,String> opts,String key)throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,key));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" input "+p);
        return p;
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String>warnings)throws Exception {
        int length=integer(opts,"sequence-length",-1,1), width=integer(opts,"motif-width",-1,1);
        if (width>length || length-width+1>5000000) throw new IOException("Require motif within sequence and at most 5,000,000 attainable site positions");
        int n=length-width+1,motifs=integer(opts,"motif-count",1,1);
        int min=integer(opts,"min-region",0,0),max=integer(opts,"max-region",0,0);
        if (min!=0 && max!=0 && min>=max) throw new IOException("Minimum region must be smaller than maximum region");
        boolean local=flag(opts,"local"),flip=flag(opts,"flip");
        double evalue=CentrimoCounts.number(opts.getOrDefault("evalue","10"));
        if (evalue<=0) throw new IOException("E-value threshold must be positive");
        CentrimoWindows.Counts pos,neg=null;
        if (opts.containsKey("counts")) {
            for (String k:List.of("sites","control-sites","min-score","flip"))
                if (opts.containsKey(k)) throw new IOException("--"+k+" is incompatible with an already aggregated histogram");
            var h=CentrimoCounts.histogram(input(opts,"counts"),n,integer(opts,"total-sites",-1,0),
                    opts.containsKey("control-total-sites")?integer(opts,"control-total-sites",-1,0):null,warnings);
            pos=h[0];
            if (h.length==2) neg=h[1];
        } else {
            if (opts.containsKey("total-sites")||opts.containsKey("control-total-sites")) throw new IOException("Eligible totals are derived from site rows");
            double threshold=CentrimoCounts.number(opts.getOrDefault("min-score","5"));
            pos=CentrimoCounts.observations(input(opts,"sites"),n,threshold,flip);
            if (opts.containsKey("control-sites")) neg=CentrimoCounts.observations(input(opts,"control-sites"),n,threshold,flip);
        }
        var result=CentrimoWindows.test(pos,min,max,local,motifs,evalue,warnings);
        try (var table=VariantScoreAnalysis.output(dir,"site_counts.tsv",neg==null?new String[]{"position","primary"}:new String[]{"position","primary","control"})) {
            for (int i=0;i<n;i++) {
                double center=i-(n-1)*.5;
                if (neg==null)table.printRecord(center,pos.bins()[i]);
                else table.printRecord(center,pos.bins()[i],neg.bins()[i]);
            }
        }
        emitRegions(dir,result,motifs,pos,neg);
        try (var t=VariantScoreAnalysis.output(dir,"summary.tsv","sequence_length","motif_width","total_width","primary_total","control_total",
                "tested_windows","min_width","max_width","retained_regions","motifs_tested")) {
            t.printRecord(length,width,n,pos.total(),neg==null?"NA":neg.total(),result.tests(),result.minWidth(),result.maxWidth(),result.regions().size(),motifs);
        }
        manifest.put("input_kind",opts.containsKey("counts")?"observed_histogram":"precalled_sites");
        manifest.put("tested_windows",result.tests());
        manifest.put("retained_regions",result.regions().size());
    }

    private static void emitRegions(Path dir,CentrimoWindows.Result result,int motifs,CentrimoWindows.Counts pos,
            CentrimoWindows.Counts neg)throws IOException {
        int n=pos.bins().length;
        double[] sums=neg==null?null:CentrimoWindows.prefix(neg.bins());
        try (var best=VariantScoreAnalysis.output(dir,"best.tsv",COLUMNS);var regions=VariantScoreAnalysis.output(dir,"regions.tsv",COLUMNS)) {
            int rank=0;
            for (var r:result.regions()) {
                Object negSites="NA",negTotal="NA",negAdjusted="NA",fisher="NA";
                double chance=(double)r.width()/n;
                if (neg!=null) {
                    double k=sums[r.last()+1]-sums[r.first()];
                    negSites=k;
                    negTotal=neg.total();
                    negAdjusted=CentrimoWindows.adjust(CentrimoWindows.logTail(k,neg.total(),chance),result.tests());
                    fisher=CentrimoWindows.adjust(CentrimoWindows.logFisher(r.sites(),pos.total(),k,neg.total()),result.tests());
                }
                Object[] row={++rank,r.first()+(r.width()-n)*.5,r.width(),n,r.sites(),pos.total(),chance,
                        r.logP(),r.logAdjusted(),r.logAdjusted()+Math.log(motifs),negSites,negTotal,negAdjusted,fisher};
                regions.printRecord(row);
                if (rank==1)best.printRecord(row);
            }
        }
    }
}
