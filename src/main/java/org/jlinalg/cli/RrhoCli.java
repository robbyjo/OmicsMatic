/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.HyperGeometric;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R045 compares two cell-specific expression signatures. Keep article and script outputs distinct. */
final class RrhoCli {
    private RrhoCli() {}
    private static final String HELP = """
            rrho compare --ptsd PTSD.tsv --mdd MDD.tsv --celltype LABEL --out NEW [--step 20]
              Each TSV needs Celltype, Genename, FDR, log2FC. Use complete differential-expression tables.
              Reports the paper's RRHO 1.46.0 forward enrichment and the authors' RRHO2 stratified
              -log10(p) and log10(odds) maps, quadrant maxima and intersecting genes.
              Raw scores only. Inspect exclusion and zero-FDR warnings before interpreting overlaps.
              SKIP3. Restore missing files. FAIL2. Correct inputs or choose a finer step and retry in a new directory.
              See docs/literature/rrho.md for version, ordering and boundary details.
            """;
    private record Raw(String name, double fdr, double fc) {}
    private record Gene(String name, double fdr, double fc, double effective, double score) {}
    private record Peak(String quadrant, int row, int col, int a, int b, double score) {}
    private record Signature(List<Gene> ranked, int positives, Map<String,Integer> ranks) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("compare")) throw new IllegalArgumentException("Choose compare");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("ptsd","mdd","celltype","step","out"));
            return VariantScoreAnalysis.execute("rrho",args[0],opts,out,err,(dir,m,w)->{
                var p = input(opts,"ptsd");
                var q = input(opts,"mdd");
                var label = FollowupSupport.required(opts,"celltype");
                int step = FollowupSupport.integer(opts,"step",20,1,Integer.MAX_VALUE);
                var x = read(p.path(),label,"PTSD",w);
                var y = read(q.path(),label,"MDD",w);
                Set<String> common = new HashSet<>(x.keySet());
                common.retainAll(y.keySet());
                if (common.size() != x.size() || common.size() != y.size())
                    w.add("WARNING. Intersection retained " + common.size() + " genes from " + x.size()
                            + " PTSD and " + y.size() + " MDD rows. Review excluded.tsv.");
                if (common.size() < 2) throw new IOException("Supply at least two common identifiers for " + label);
                var first = rank(x,common);
                var second = rank(y,common);
                int n = common.size(), size = (n-1)/step + 1;
                int cut1 = boundary(first, size, step, "PTSD");
                int cut2 = boundary(second, size, step, "MDD");
                int gap = (int) Math.rint(size*.05);
                try (var ranks = output(dir,"ranks.tsv","list","rank","gene","FDR","effective_FDR","log2FC","DDE");
                     var excluded = output(dir,"excluded.tsv","list","gene")) {
                    for (var entry : List.of(Map.entry("PTSD",first),Map.entry("MDD",second))) {
                        var s = entry.getValue();
                        for (var g : s.ranked)
                            ranks.printRecord(entry.getKey(),s.ranks.get(g.name),g.name,g.fdr,g.effective,g.fc,g.score);
                        var source = entry.getKey().equals("PTSD") ? x : y;
                        for (var name : source.keySet()) if (!common.contains(name)) excluded.printRecord(entry.getKey(),name);
                    }
                }
                scan(dir,first,second,size,step,cut1,cut2,gap);
                p.check();
                q.check();
                m.put("ptsd_sha256",p.sha256());
                m.put("mdd_sha256",q.sha256());
                m.put("celltype",label);
                m.put("shared_genes",n);
                m.put("step",step);
                m.put("grid_size",size);
                m.put("boundary_fraction",.05);
                m.put("blank_strip",gap);
                m.put("ptsd_positive_steps",cut1);
                m.put("mdd_positive_steps",cut2);
                m.put("multiple_testing","none");
                w.add("WARNING. The article names RRHO 1.46.0 but the study script calls RRHO2. Use forward columns for the former and stratified maps for the latter. These raw maxima do not establish gene-level significance.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See rrho --help.");
            return 2;
        }
    }

    private static Map<String,Gene> read(Path path, String label, String which, List<String> warnings) throws Exception {
        var rows = new ArrayList<Raw>();
        double minimum = Double.POSITIVE_INFINITY;
        int zeros = 0;
        try (var t = open(path,"Celltype","Genename","FDR","log2FC")) {
            for (var r : t) {
                if (!label.equals(field(r,"Celltype"))) continue;
                var id = field(r,"Genename");
                if (id.equals("NA") || !id.strip().equals(id) || id.codePoints().anyMatch(Character::isISOControl))
                    throw new IOException("Check " + which + " Genename at row " + r.getRecordNumber());
                double fdr = number(field(r,"FDR"),"FDR");
                if (fdr < 0 || fdr > 1) throw new IOException(which + " FDR must be in [0,1]");
                if (fdr > 0) minimum = Math.min(minimum,fdr);
                else zeros++;
                rows.add(new Raw(id,fdr,number(field(r,"log2FC"),"log2FC")));
            }
        }
        if (rows.isEmpty()) throw new IOException("Check --celltype. No " + which + " rows for " + label);
        if (!Double.isFinite(minimum)) throw new IOException("Supply at least one positive " + which + " FDR for " + label);
        if (zeros > 0) warnings.add("WARNING. " + which + " used minimum positive FDR " + minimum
                + " for " + zeros + " zeros before gene intersection. Inspect ranks.tsv.");
        var result = new LinkedHashMap<String,Gene>();
        for (var r : rows) {
            double effective = r.fdr == 0 ? minimum : r.fdr;
            double score = -Math.log10(effective) * r.fc;
            if (!Double.isFinite(score)) throw new IOException("Check expression scale for " + r.name);
            var gene = new Gene(r.name,r.fdr,r.fc,effective,score == 0 ? 0 : score);
            if (result.put(r.name,gene) != null)
                throw new IOException("Duplicate " + which + " Genename in selected cell type: " + r.name);
        }
        return result;
    }

    private static Signature rank(Map<String,Gene> all, Set<String> common) {
        var list = all.values().stream().filter(g -> common.contains(g.name))
                .sorted(Comparator.comparingDouble(Gene::score).reversed()).toList();
        var index = new HashMap<String,Integer>();
        int positive = 0;
        for (int i = 0; i < list.size(); i++) {
            index.put(list.get(i).name,i+1);
            if (list.get(i).score > 0) positive++;
        }
        return new Signature(list,positive,index);
    }

    private static int boundary(Signature list, int size, int step, String name) throws IOException {
        int cut = list.positives == 0 ? 0 : 1+(list.positives-1)/step;
        if (cut == 0 || cut == size)
            throw new IOException(name + " needs positive and nonpositive DDE ranks on the sampled grid. Check signs or reduce --step");
        return cut;
    }

    // R uses n-a+1 white balls. Its enrichment tail therefore has population n+1.
    static double enrichment(int n, int a, int b, int overlap) throws IOException {
        if (overlap == 0) return 0;
        double score = -HyperGeometric.cumulative(overlap-1, a, (double)n-a+1, b, false, true) / Math.log(10);
        if (!Double.isFinite(score)) throw new IOException("Undefined hypergeometric probability. Check input scale");
        return score == 0 ? 0 : score;
    }

    static double logOdds(int n, int a, int b, int overlap) {
        double both = overlap+1.0;
        return Math.log10((both*((double)n-a-b+both))/((a-overlap+1.0)*(b-overlap+1.0)));
    }

    private static int bucket(int rank, int step) {
        return rank == 1 ? 0 : 1+(rank-2)/step;
    }

    private static void scan(Path dir, Signature first, Signature second, int size, int step,
                             int cut1, int cut2, int gap) throws Exception {
        int n = first.ranked.size(), used = 0;
        int[] forward = new int[size+1], reverse = new int[size+1], suffix = new int[size];
        var pPeaks = new LinkedHashMap<String,Peak>();
        var orPeaks = new LinkedHashMap<String,Peak>();
        var heat = new RrhoHeatmap(size + gap);
        // Every second-list gene enters one prefix bin and one reversed-prefix bin exactly once.
        // Traverse R's column-major order so equal maxima keep the first grid location.
        try (var out = Files.newBufferedWriter(dir.resolve("grid.tsv"))) {
            out.write("row\tcolumn\tptsd_rank\tmdd_rank\tquadrant\tforward_overlap\tforward_neg_log10_p\t"
                    + "reversed_ptsd\ttest_ptsd_size\ttest_overlap\tneg_log10_p\tlog10_odds\n");
            for (int j = 0; j < size; j++) {
                int b = j*step + 1;
                while (used < b) {
                    int x = first.ranks.get(second.ranked.get(used++).name);
                    forward[bucket(x,step)]++;
                    reverse[bucket(n+1-x,step)]++;
                }
                int count = 0;
                for (int i = 0; i < size; i++) {
                    count += reverse[i];
                    suffix[size-1-i] = count;
                }
                int normal = 0;
                for (int i = 0; i < size; i++) {
                    int a = i*step + 1;
                    normal += forward[i];
                    boolean up1 = i < cut1, up2 = j < cut2, flip = up1 != up2;
                    String quadrant = up1 ? (up2 ? "uu" : "ud") : (up2 ? "du" : "dd");
                    int tested = flip ? (size-1-i)*step+1 : a;
                    int common = flip ? suffix[i] : normal;
                    double enrichment = enrichment(n,a,b,normal);
                    double value = flip ? enrichment(n,tested,b,common) : enrichment;
                    double odds = logOdds(n,tested,b,common);
                    int row = i + 1 + (up1 ? 0 : gap);
                    int col = j + 1 + (up2 ? 0 : gap);
                    out.write(row+"\t"+col+"\t"+a+"\t"+b+"\t"+quadrant+"\t"+normal+"\t"+enrichment
                            +"\t"+flip+"\t"+tested+"\t"+common+"\t"+value+"\t"+odds+"\n");
                    heat.add(row-1,col-1,value,odds);
                    if (!pPeaks.containsKey(quadrant) || value > pPeaks.get(quadrant).score)
                        pPeaks.put(quadrant,new Peak(quadrant,row,col,a,b,value));
                    if (!orPeaks.containsKey(quadrant) || odds > orPeaks.get(quadrant).score)
                        orPeaks.put(quadrant,new Peak(quadrant,row,col,a,b,odds));
                }
            }
        }
        try (var maxima = output(dir,"maxima.tsv","metric","quadrant","row","column","ptsd_rank","mdd_rank","score","genes");
             var genes = output(dir,"genes.tsv","metric","quadrant","gene","ptsd_rank","mdd_rank")) {
            for (var metric : List.of("hyper","fisher")) {
                var peaks = metric.equals("hyper") ? pPeaks : orPeaks;
                for (var q : List.of("uu","dd","ud","du")) {
                    var p = peaks.get(q);
                    int total = 0;
                    // RRHO2 reports intersections of inclusive tails in the original ranks.
                    int start = q.charAt(0) == 'u' ? 1 : p.a;
                    int end = q.charAt(0) == 'u' ? p.a : n;
                    for (int a = start; a <= end; a++) {
                        String name = first.ranked.get(a-1).name;
                        int b = second.ranks.get(name);
                        if (q.charAt(1) == 'u' ? b <= p.b : b >= p.b) {
                            genes.printRecord(metric,q,name,a,b);
                            total++;
                        }
                    }
                    maxima.printRecord(metric,q,p.row,p.col,p.a,p.b,p.score,total);
                }
            }
        }
        heat.render(dir);
    }
}
