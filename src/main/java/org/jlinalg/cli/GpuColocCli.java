/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** CPU implementation of the gpu-coloc BF comparison for one pair of signal blocks. */
final class GpuColocCli {
    private GpuColocCli() {}

    private static final String HELP = """
            gpu-coloc --left TSV --right TSV --out NEW [--left-type lbf|quant|cc] [--right-type lbf|quant|cc]
              [--left-sdy 1] [--right-sdy 1] [--p1 1e-4] [--p2 1e-4] [--p12 5e-6] [--overlap 0.5] [--h4 0.9] [--h4-rule gt|ge]
            Native Java CPU. One genomic region per run. Use exact, allele-aligned variant IDs on one build.
            Each TSV has signal, variant and either lbf (natural log, default) or beta and se for quant or cc.
            Supply phenotype SD only for quant. Omit absent variants. Use distinct names across studies.
            Inspect pairs.tsv for all pairs and results.tsv for retained pairs. See docs/gpu-coloc.md.
            SKIP3. Restore missing files. FAIL2. Correct invalid input or options. Use a fresh output path.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("left","right","out","left-type","right-type",
                    "left-sdy","right-sdy","p1","p2","p12","overlap","h4","h4-rule"));
            return VariantScoreAnalysis.execute("gpu-coloc","pairs",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check gpu-coloc --help and retry.");
            return 2;
        }
    }

    private record Block(Map<String,GpuColoc.Signal> signals, Set<String> variants) {}

    private static Block read(Pin pin, String side, Map<String,String> options) throws IOException {
        var block = new Block(new LinkedHashMap<>(),new HashSet<>());
        String type = options.getOrDefault(side+"-type","lbf");
        String sd = side+"-sdy";
        if (options.containsKey(sd) && !type.equals("quant"))
            throw new IOException("--" + sd + " applies only to quant");
        double prior = switch (type) {
            case "quant" -> 0.15 * number(options.getOrDefault(sd,"1"),sd);
            case "cc" -> 0.2;
            case "lbf" -> 1;
            default -> throw new IOException("Choose lbf, quant or cc for --" + side + "-type");
        };
        if (!(prior > 0)) throw new IOException("Use a positive phenotype SD for " + side);
        boolean logs = type.equals("lbf");
        try (var table = open(pin.path(),"signal","variant")) {
            var header = table.getHeaderNames();
            if (logs ? !header.contains("lbf") : !header.containsAll(List.of("beta","se")))
                throw new IOException("Check " + side + " columns and --" + side + "-type");
            for (var row : table) {
                String signal = field(row,"signal"), v = field(row,"variant");
                double bf = logs ? number(field(row,"lbf"),"lbf")
                        : GpuColoc.abf(number(field(row,"beta"),"beta"),number(field(row,"se"),"se"),prior);
                block.signals.computeIfAbsent(signal,GpuColoc.Signal::new).add(v,bf);
                block.variants.add(v);
            }
        }
        if (block.signals.isEmpty()) throw new IOException("Supply signal rows on the " + side);
        block.signals.values().forEach(GpuColoc.Signal::finish);
        return block;
    }

    private static double probability(Map<String,String> opt, String key, String fallback, boolean prior)
            throws IOException {
        double value = number(opt.getOrDefault(key,fallback),key);
        if (prior ? value <= 0 || value >= 1 : value < 0 || value > 1)
            throw new IOException("Check --" + key + (prior ? " in (0,1)" : " in [0,1]"));
        return value;
    }

    private static void analyze(Map<String,String> opt, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        String rule = opt.getOrDefault("h4-rule","gt");
        if (!rule.equals("gt") && !rule.equals("ge")) throw new IOException("Choose gt or ge for --h4-rule");
        var settings = new GpuColoc.Options(probability(opt,"p1","1e-4",true),probability(opt,"p2","1e-4",true),
                probability(opt,"p12","5e-6",true),probability(opt,"overlap","0.5",false),probability(opt,"h4","0.9",false),rule.equals("gt"));
        if (settings.p12() > Math.min(settings.p1(),settings.p2()))
            throw new IOException("Use p12 no greater than either single-trait prior");
        var a = input(opt,"left");
        var b = input(opt,"right");
        m.put("block_sha256",Map.of("left",a.sha256(),"right",b.sha256()));
        m.put("engine","Java CPU, double precision, distinct-variant accumulation");
        m.put("parameters",Map.of("p1",settings.p1(),"p2",settings.p2(),"p12",settings.p12(),
                "overlap",settings.overlap(),"h4",settings.h4(),"h4_rule",rule));
        Block left = read(a,"left",opt), right = read(b,"right",opt);
        String[] header = {"signal1","signal2","lead1","lead2","shared","overlap1","overlap2",
                "PP.H0","PP.H1","PP.H2","PP.H3","PP.H4","status"};
        Map<String,Long> counts = new TreeMap<>();
        long single = 0;
        try (var pairs = output(dir,"pairs.tsv",header); var results = output(dir,"results.tsv",header)) {
            for (var x : left.signals.values()) for (var y : right.signals.values()) {
                var p = GpuColoc.compare(x,y,left.variants,right.variants,settings);
                var pp = p.posterior();
                if (pp != null && p.n() == 1) single++;
                Object[] row = {x.name,y.name,x.lead,y.lead,p.n(),p.overlap1(),p.overlap2(),
                        "NA","NA","NA","NA","NA",p.status()};
                if (pp != null) for (int i=0; i<5; i++) row[7+i] = pp[i];
                counts.merge(p.status(),1L,Long::sum);
                pairs.printRecord(row);
                if (p.status().equals("retained")) results.printRecord(row);
            }
        }
        m.put("pair_counts",counts);
        if (single > 0) warnings.add(single + " tested pairs share one variant. Inspect coverage before interpreting H4. "
                + "The upstream float32 subtraction can yield undefined posteriors for concentrated signals.");
        if (!counts.containsKey("retained"))
            warnings.add("No pairs retained. Check pairs.tsv, genome build, variant IDs, signal names and thresholds.");
        a.check();
        b.check();
    }
}
