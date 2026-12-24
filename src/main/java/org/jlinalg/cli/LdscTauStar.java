/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.LdscAnnotations.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.LdscStratifiedPlan.number;

/** P092 Figure 6 and the public scripts define different tests and BH families. */
final class LdscTauStar {
    private LdscTauStar() {}
    static final String HELP = """
            ldsc-tools tau-star --models TSV --out NEW
              P092 comparison using original LDSC files or native partitioned fits with 200 blocks.
              Required TSV fields: family family_size trait annotation format path column annot_chr m_chr
              Use ldsc with an output prefix and @ chromosome prefixes, or native with a trait directory
              and NA for both chromosome prefixes. The target is the first annotation in each fit.
              Supply all trait by annotation pairs. family_size is the total planned number per family.
              Read WARNINGS.md before using tests.tsv. Figure 6 and released scripts differ.
              SKIP3 restore missing files. FAIL2 verify order, h2, reference and complete families.
              See docs/literature/ldsc-taustar.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        args = Arrays.stream(args).filter(s -> !s.equals("--no-config") && !s.equals("--no-log"))
                .toArray(String[]::new);
        try {
            var opts = FollowupSupport.options(args, Set.of("models","out"));
            return VariantScoreAnalysis.execute("ldsc-tools","tau-star",opts,out,err,
                    (dir,meta,warnings) -> new LdscTauStar().analyze(input(opts,"models"),dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldsc-tools tau-star --help.");
            return 2;
        }
    }

    private record Model(String format, Path path, String column, String annot, String m) {}
    private record Row(Model model, LdscTauOriginal.Data data, LdscTauStatistics.Estimate tau) {}
    private record Definition(int size, String format, String m, long common, long rows) {}
    private record Target(String column, String prefix, double sd) {}
    private final List<Pin> pins = new ArrayList<>();
    private final Map<Key,Row> rows = new LinkedHashMap<>();
    private final Map<String,List<Key>> groups = new LinkedHashMap<>();
    private final Map<String,Definition> definitions = new HashMap<>();

    private static String label(CSVRecord r, String name) throws IOException {
        String s = field(r,name);
        if ("NA".equals(s) || !s.equals(s.strip())) throw new IOException("Check " + name + " at row " + r.getRecordNumber());
        return s;
    }

    private void analyze(Pin plan, Path dir, Map<String,Object> meta, List<String> warnings) throws IOException {
        pins.add(plan);
        var source = new LdscTauOriginal();
        var used = new HashSet<Path>();
        var targets = new HashMap<List<String>,Target>();
        try (var table = open(plan.path(),"family","family_size","trait","annotation","format","path","column","annot_chr","m_chr")) {
            for (var r : table) {
                var k = new Key(label(r,"family"), label(r,"trait"), label(r,"annotation"));
                if (rows.containsKey(k)) throw new IOException("Duplicate test " + k);
                int size = positive(field(r,"family_size"),"family_size");
                String fmt = label(r,"format"), col = label(r,"column");
                var path = plan.path().resolveSibling(label(r,"path")).normalize();
                if (!used.add(path)) throw new IOException("Repeated fit path " + path + ". Use one target-first fit per pair");
                String annot = field(r,"annot_chr"), m = field(r,"m_chr");
                LdscTauOriginal.Data d;
                if (fmt.equals("native")) {
                    if (!annot.equals("NA") || !m.equals("NA"))
                        throw new IOException("Native rows require NA for annot_chr and m_chr");
                    d = readNative(path,k.trait(),col);
                } else if (fmt.equals("ldsc")) {
                    annot = plan.path().resolveSibling(annot).normalize().toString();
                    m = plan.path().resolveSibling(m).normalize().toString();
                    d = source.read(path,col,annot,m);
                } else throw new IOException("Choose native or ldsc at " + k);
                var def = new Definition(size,fmt,m,d.reference(),d.rows());
                if (!def.equals(definitions.computeIfAbsent(k.family(), x -> def)))
                    throw new IOException("Check family size, format and shared reference for " + k);
                var model = new Model(fmt,path,col,annot,m);
                var target = new Target(col,annot,d.sd());
                if (!target.equals(targets.computeIfAbsent(List.of(k.family(),k.annotation()), x -> target)))
                    throw new IOException("Inconsistent annotation across traits at " + k);
                var tau = LdscTauStatistics.study(d.deletes(), d.reference(), d.sd(), d.h2());
                rows.put(k, new Row(model,d,tau));
                groups.computeIfAbsent(k.family(), x -> new ArrayList<>()).add(k);
            }
        }
        if (rows.isEmpty()) throw new IOException("No planned hypotheses");
        warnings.add("P092 METHODS DIFFER. Figure 6 uses one-sided tests across annotations within each trait. "
                + "The scripts use two-sided tests and pool only positive estimates across traits. "
                + "Review q_figure, q_script and the actual family sizes. Use script results only to audit that selection.");
        warnings.add("Check the target-first model, conditioning panels, common SNP counts and trait labels. "
                + "Original files use the observed h2 printed in the log. Native fits retain full precision.");
        source.verify(meta);
        if (meta.containsKey("generic_ldsc_column_warning"))
            warnings.add("Generic L2_0 label. Verify the first annotation against the original LD panel.");
        var hashes = new LinkedHashMap<String,String>();
        for (var p : pins) {
            p.check();
            hashes.put(p.path().toString(),p.sha256());
        }
        meta.put("models_and_native_sha256",hashes);
        meta.put("hypotheses",rows.size());
        meta.put("families",groups.size());
        write(dir,warnings);
    }

    private Path pin(Path path) throws IOException {
        pins.add(Pin.read(path));
        return path;
    }

    private static Double optional(CSVRecord row, String name) throws IOException {
        String s = field(row,name);
        return s.equals("NA") ? null : number(s,name);
    }

    private LdscTauOriginal.Data readNative(Path dir, String trait, String col) throws IOException {
        long count, all;
        double sd, h2;
        List<String> order = new ArrayList<>();
        try (var table = open(pin(dir.resolve("tau-star.tsv")), "annotation","trait","blocks","frequency",
                "universe","rows","sd_within_all","observed_h2","chromosomes","min_per_chromosome")) {
            var lines = table.getRecords();
            if (lines.isEmpty()) throw new IOException("Missing native fit at " + dir);
            var r = lines.get(0);
            if (!field(r,"annotation").equals(col) || !field(r,"trait").equals(trait)
                    || !field(r,"blocks").equals("200") || !field(r,"frequency").equals("common")
                    || !field(r,"chromosomes").equals("22") || positive(field(r,"min_per_chromosome"),"rows") < 2)
                throw new IOException("Check first target, trait, 200 blocks and common model for all 22 chromosomes at " + dir);
            count = positive(field(r,"universe"),"common reference");
            all = positive(field(r,"rows"),"all annotation rows");
            if (count > all) throw new IOException("Common count exceeds total rows at " + dir);
            sd = number(field(r,"sd_within_all"),"sd_within_all");
            h2 = number(field(r,"observed_h2"),"observed_h2");
            for (var line : lines) order.add(field(line,"annotation"));
        }
        double[] deletes = new double[200];
        try (var table = open(pin(dir.resolve("deletes.tsv")), "block","start","end",col,"intercept")) {
            var header = new ArrayList<>(List.of("block","start","end"));
            header.addAll(order);
            header.add("intercept");
            if (!table.getHeaderNames().equals(header)) throw new IOException("Delete column order differs at " + dir);
            int n = 0, start = 0;
            for (var r : table) {
                int end = positive(field(r,"end"),"end");
                if (n >= 200 || positive(field(r,"block"),"block") != n+1
                        || !field(r,"start").equals(Integer.toString(start)) || end <= start)
                    throw new IOException("Check the 200 ordered delete intervals at " + dir);
                deletes[n++] = number(field(r,col),col);
                start = end;
            }
            if (n != 200) throw new IOException("Need 200 delete coefficients at " + dir);
        }
        try (var table = open(pin(dir.resolve("overlap.tsv")), "annotation","enrichment","enrichment_se","enrichment_p")) {
            var data = table.getRecords();
            if (data.size() != order.size()) throw new IOException("Overlap width differs at " + dir);
            for (int i=0;i<order.size();i++) if (!field(data.get(i),"annotation").equals(order.get(i)))
                throw new IOException("Overlap order differs at " + dir);
            var r = data.get(0);
            Double se = optional(r,"enrichment_se"), p = optional(r,"enrichment_p");
            if ((p != null && (p < 0 || p > 1)) || (se != null && se < 0))
                throw new IOException("Check enrichment uncertainty at " + dir);
            return new LdscTauOriginal.Data(sd,count,all,h2,deletes,optional(r,"enrichment"),se,p);
        }
    }

    private static Object value(Double n) { return n == null ? "NA" : n; }

    private void write(Path dir, List<String> warnings) throws IOException {
        int differences = 0, zeros = 0;
        try (var tests = output(dir,"tests.tsv","family","trait","annotation","sd","reference","rows","h2",
                     "mean","se","z","p_two","p_positive","q_script","q_figure","hit_script","hit_figure",
                     "enrichment","enrichment_se","enrichment_p","log_p_two","log_p_positive","log_q_script",
                     "log_q_figure","figure_n","script_n","column","format","path");
             var summary = output(dir,"families.tsv","family","pairs","traits","annotations","script_n",
                     "script_hits","figure_hits","different_decisions")) {
            for (var entry : groups.entrySet()) {
                String family = entry.getKey();
                var keys = entry.getValue();
                var pos = new ArrayList<Key>();
                var annotations = new HashSet<String>();
                var traits = new LinkedHashMap<String,List<Key>>();
                var two = new HashMap<Key,Value>();
                var upper = new HashMap<Key,Value>();
                for (var k : keys) {
                    annotations.add(k.annotation());
                    traits.computeIfAbsent(k.trait(), x -> new ArrayList<>()).add(k);
                    var tau = rows.get(k).tau();
                    two.put(k,tau.two());
                    upper.put(k,tau.positive());
                    if (tau.mean() > 0) pos.add(k);
                }
                if (keys.size() != definitions.get(family).size() || (long)traits.size()*annotations.size() != keys.size())
                    throw new IOException("Supply every planned trait by annotation pair for " + family);
                var script = new HashMap<Key,Adjusted>();
                var figure = new HashMap<Key,Adjusted>();
                if (!pos.isEmpty()) adjust(pos,two,true,script);
                for (var set : traits.values()) adjust(set,upper,true,figure);
                int s = 0, f = 0, diff = 0;
                for (var k : keys) {
                    var row = rows.get(k);
                    var d = row.data();
                    var t = row.tau();
                    var a = script.get(k);
                    var b = figure.get(k);
                    boolean hs = a != null && a.p() < .1, hf = b.p() < .1;
                    if (hs) s++;
                    if (hf) f++;
                    if (hs != hf) diff++;
                    if (t.two().p() == 0 || t.positive().p() == 0) zeros++;
                    tests.printRecord(family,k.trait(),k.annotation(),d.sd(),d.reference(),d.rows(),d.h2(),
                            t.mean(),t.se(),t.z(),t.two().p(),t.positive().p(),a == null ? "NA" : a.p(),b.p(),hs,hf,
                            value(d.enrichment()),value(d.enrichmentSe()),value(d.enrichmentP()),t.two().logP(),
                            t.positive().logP(),a == null ? "NA" : a.logP(),b.logP(),annotations.size(),pos.size(),
                            row.model().column(),row.model().format(),row.model().path());
                }
                differences += diff;
                summary.printRecord(family,keys.size(),traits.size(),annotations.size(),pos.size(),s,f,diff);
            }
        }
        if (differences > 0) warnings.add("DIFFERENT DECISIONS. " + differences + " tests disagree at 10% FDR. Inspect both definitions.");
        if (zeros > 0) warnings.add("Probability underflow. Read the natural log columns for very small P values.");
    }
}
