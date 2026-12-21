/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

final class LavaPartitionCli {
    private LavaPartitionCli() {}

    private static final String HELP = """
            lava partition --ref-prefix PLINK_PREFIX --out NEW
              [--min-size 2500] [--window 200] [--maf 0.01] [--split-prop 0.1]
              [--margin 0.01] [--maximum 0.25] [--refine true] [--metric false]
              Native LD partitioning for one sorted BED/BIM/FAM region using all samples.
              Sizes and window are in retained variants. Use --min-size 1000 for the
              upstream default. No accepted split returns SKIP3 and no block table.
            lava r051 --nonpar PREFIX --par1 PREFIX --par2 PREFIX --loci FILE --out NEW
              [--exclude FILE] verifies the study's X intervals and computes block-count ratios.
              Use the authors' full locfile and separate European reference panels.
              --exclude takes an optional single LOC column of excluded autosomal IDs.
              See docs/literature/lavapart.md and read WARNINGS.md before using the ratios.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        return executeArgs(false,args,out,err);
    }

    static int study(String[] args, PrintStream out, PrintStream err) {
        return executeArgs(true,args,out,err);
    }

    private static int executeArgs(boolean study, String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = study ? Set.of("out","nonpar","par1","par2","loci","exclude")
                    : Set.of("out","ref-prefix","min-size","window","maf","split-prop","margin","maximum","refine","metric");
            var o = FollowupSupport.options(args,keys);
            return execute("lava",study ? "r051" : "partition",o,out,err,(dir,m,w) -> {
                LavaPartition.Settings s = study ? LavaPartition.Settings.study() :
                        new LavaPartition.Settings(positive(o.getOrDefault("min-size","2500"),"min-size"),
                                positive(o.getOrDefault("window","200"),"window"),
                                number(o.getOrDefault("maf","0.01"),"maf"),
                                number(o.getOrDefault("split-prop","0.1"),"split-prop"),
                                number(o.getOrDefault("margin","0.01"),"margin"),
                                number(o.getOrDefault("maximum","0.25"),"maximum"),
                                flag(o,"refine",true));
                m.put("partitioning","LAVA LD, R051 convention");
                if (study) {
                    var nonpar = panel(o,"nonpar",s,dir,m,w,false);
                    var par1 = panel(o,"par1",s,dir,m,w,false);
                    var par2 = panel(o,"par2",s,dir,m,w,false);
                    LavaPartitionStudy.report(o,dir,m,w,nonpar,par1,par2);
                } else panel(o,"ref-prefix",s,dir,m,w,flag(o,"metric",false));
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See lava partition --help.");
            return 2;
        }
    }

    private static boolean flag(Map<String,String> o, String key, boolean defaultValue) throws IOException {
        return switch (o.getOrDefault(key,Boolean.toString(defaultValue))) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Set --"+key+" to true or false");
        };
    }

    private static LavaPartition.Result panel(Map<String,String> o, String key, LavaPartition.Settings s,
            Path dir, Map<String,Object> m, List<String> warnings, boolean metric) throws IOException {
        Path prefix = Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        String tag = key.equals("ref-prefix") ? "" : key+"-";
        var pins = new ArrayList<Pin>();
        for (String ext : List.of("bed","bim","fam")) {
            Pin p = Pin.read(Path.of(prefix+"."+ext));
            pins.add(p);
            m.put(tag+ext+"_sha256",p.sha256());
        }
        var r = LavaPartition.run(prefix,s);
        for (var pin : pins) pin.check();
        m.put(tag+"chromosome",r.chromosome());
        m.put(tag+"samples",r.samples());
        m.put(tag+"female_fam",r.female());
        m.put(tag+"retained",r.retained());
        m.put(tag+"variants",r.variants());
        m.put(tag+"breakpoints",r.cuts().size());
        if (r.missingSites()>0) warnings.add(key+" has "+r.missingSites()
                +" retained sites with missing calls. Check missingness. Centering uses the full sample count.");
        try (var meta = output(dir,tag+"panel.tsv","samples","variants","retained","min_size","window",
                "maf","split_prop","margin","maximum","refine")) {
            meta.printRecord(r.samples(),r.variants(),r.retained(),s.minimum(),s.window(),s.maf(),
                    s.proportion(),s.tolerance(),s.maximum(),s.refine());
        }
        if (r.cuts().isEmpty()) {
            if (key.equals("par2")) return r;
            throw new Unavailable("No accepted split for "+r.retained()+" retained markers. Check the reference, "
                    +"minimum size, frequency and LD cutoffs. No single block was inferred");
        }
        if (metric) {
            try (var metrics = output(dir,tag+"metrics.tsv","INDEX_FILT","METRIC")) {
                for (int i=0; i<r.metrics().length; i++) metrics.printRecord(i,r.metrics()[i]);
            }
        }
        try (var breaks = output(dir,tag+"breaks.tsv","RANK","METRIC","METRIC_MIN","INDEX_FILT","INDEX_ALL",
                    "POSITION","POS_LOWER","POS_UPPER");
             var blocks = output(dir,tag+"blocks.tsv","start","stop","size.filt","size.all")) {
            breaks.printRecord(0,0,0,0,0,r.first(),"NA","NA");
            int start = r.first(), filtered = 0, raw = 0;
            for (var c : r.cuts()) {
                if (c.bp()<=start) throw new IOException("Repeated or reversed breakpoint. Review tied coordinates");
                breaks.printRecord(c.rank(),c.score(),c.minimum(),c.filtered(),c.raw(),c.bp(),c.lower(),c.upper());
                blocks.printRecord(start,c.bp()-1,c.filtered()-filtered,c.raw()-raw);
                start = c.bp();
                filtered = c.filtered();
                raw = c.raw();
            }
            if (start>=r.last()) throw new IOException("Empty last interval. Review tied coordinates");
            breaks.printRecord(0,0,0,r.retained(),r.variants(),r.last(),"NA","NA");
            blocks.printRecord(start,r.last()-1,r.retained()-filtered,r.variants()-raw);
        }
        warnings.add(key+" uses R051 index differences for sizes. Count coordinate overlaps separately. "
                +"The final stop is one base before the last positive BIM position.");
        return r;
    }
}
