/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.CancellationException;

import org.jlinalg.cli.PlinkLdInputs.Marker;
import org.jlinalg.genetics.HardcallLd;
import org.jlinalg.genetics.HardcallLd.Calls;
import org.jlinalg.genetics.HardcallLd.Pair;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** PLINK-style hard-call correlation reports in selected BIM order. */
final class PlinkLdReport {
    private final Path dir;
    private final PlinkLdInputs inputs;
    private final List<Marker> markers;
    private final PlinkLdCli.Config config;
    private final LinkedHashMap<Integer,Calls> cache = new LinkedHashMap<>(256,0.75f,true);
    private final int capacity;
    private final boolean[] flipped;
    private final Map<String,Marker> anchors;
    private final Map<String,Long> counts = new LinkedHashMap<>();
    private long evaluated, undefined, written;

    PlinkLdReport(Path dir, PlinkLdInputs inputs, PlinkLdCli.Config config) {
        this(dir, inputs, config, inputs.markers(), Map.of());
    }

    PlinkLdReport(Path dir, PlinkLdInputs inputs, PlinkLdCli.Config config,
                  List<Marker> selected, Map<String,Marker> anchors) {
        this.anchors = anchors;
        this.dir = dir;
        this.inputs = inputs;
        this.config = config;
        markers = selected;
        // At most three long arrays per cached encoded row plus object and map overhead.
        long perRow = 320 + 24L*((inputs.founders()+63L)/64);
        capacity = (int)Math.max(2, Math.min(markers.size(), (128L<<20)/perRow));
        flipped = new boolean[markers.size()];
    }

    private static void checkInterrupt() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("Interrupted while calculating LD");
    }

    private Calls calls(int i) throws IOException {
        Calls c = cache.get(i);
        if (c == null) {
            c = inputs.encoded(markers.get(i));
            if (cache.size() == capacity) cache.remove(cache.keySet().iterator().next());
            cache.put(i,c);
        }
        return c;
    }

    void write(Map<String,String> options, Map<String,Object> manifest, List<String> warnings) throws IOException {
        try (var t = output(dir,"markers.tsv","INDEX","CHR","BP","SNP","A1","A2","COUNTED_ALLELE","CALLED","COUNTED_FREQ")) {
            for (int i = 0; i < markers.size(); i++) {
                Marker m = markers.get(i);
                var f = calls(i).frequencies();
                Marker anchor = anchors.get(m.id());
                flipped[i] = anchor == null ? config.minor() && f.allele1Count() > f.allele2Count()
                        : !anchor.a1().equalsIgnoreCase(m.a1());
                double freq = f.called() == 0 ? Double.NaN :
                        (flipped[i] ? f.allele2Count() : f.allele1Count())/(2.0*f.called());
                t.printRecord(i+1,m.chr(),m.bp(),m.id(),m.a1(),m.a2(),flipped[i] ? m.a2() : m.a1(),f.called(),freq);
            }
        }
        if (config.square()) square();
        else table(options,manifest);
        manifest.put("evaluated",evaluated);
        manifest.put("undefined",undefined);
        manifest.put("written",written);
        manifest.put("outcomes",counts);
        if (undefined > 0)
            warnings.add("WARNING. " + undefined + " undefined " + (config.square() ? "matrix cells remain NaN. Inspect paired-n.tsv" :
                    "pairs were omitted from plink.ld. Inspect pair-audit.tsv") + " and markers.tsv for missing or constant calls.");
        if (!config.square() && written == 0)
            warnings.add("WARNING. No pairs passed. Review the selected IDs, windows, r2 rule and founder calls before downstream use.");
    }

    private Pair compute(Calls a, Calls b) {
        Pair p = HardcallLd.pair(a,b,PlinkLdReport::checkInterrupt);
        evaluated++;
        if (p.status() != HardcallLd.Status.DEFINED) undefined++;
        return p;
    }

    private double signed(int i, int j, Pair p) {
        double r = p.correlation();
        return r != 0 && flipped[i] != flipped[j] ? -r : r;
    }

    private void square() throws IOException {
        int n = markers.size();
        long minBytes = Math.multiplyExact((long)n*n,config.binary() ? 10L : 4L);
        if (Files.getFileStore(dir).getUsableSpace() < minBytes)
            throw new IOException("Insufficient space for the two square matrices. Reduce the marker set with --extract");
        // Stream rows in order. No materialized M by M array, including for the paired counts.
        try (var ns = Files.newBufferedWriter(dir.resolve("paired-n.tsv"));
             var text = config.binary() ? null : Files.newBufferedWriter(dir.resolve("plink.ld"));
             var bin = config.binary() ? new DataOutputStream(new BufferedOutputStream(
                     Files.newOutputStream(dir.resolve("plink.ld.bin")))) : null) {
            for (int i = 0; i < n; i++) {
                Calls a = calls(i);
                for (int j = 0; j < n; j++) {
                    Pair p = compute(a,calls(j));
                    if (j > 0) ns.write('\t');
                    ns.write(Integer.toString(p.pairedCalls()));
                    double value = config.signed() ? signed(i,j,p) : p.rSquared();
                    if (bin != null) bin.writeLong(Long.reverseBytes(Double.doubleToLongBits(value)));
                    else {
                        if (j > 0) text.write('\t');
                        text.write(Double.toString(value));
                    }
                    written++;
                }
                ns.write('\n');
                if (text != null) text.write('\n');
            }
        }
    }

    private static int index(Map<String,Integer> ids, String name) throws IOException {
        Integer result = ids.get(name);
        if (result == null) throw new IOException("Unknown selected variant " + name + ". Check BIM IDs and --extract");
        return result;
    }

    private boolean[] leads(Map<String,String> o, Map<String,Object> manifest,
                            Map<String,Integer> ids) throws IOException {
        if (!o.containsKey("ld-snp") && !o.containsKey("ld-snp-list")) return null;
        boolean[] result = new boolean[markers.size()];
        if (o.containsKey("ld-snp")) result[index(ids,o.get("ld-snp"))] = true;
        else {
            var pin = AnalysisFileSupport.input(o,"ld-snp-list");
            manifest.put("lead_list_sha256",pin.sha256());
            try (var r = FollowupSupport.textReader(pin.path())) {
                int count = 0;
                for (String s; (s = r.readLine()) != null;) {
                    int i = index(ids,s);
                    if (result[i]) throw new IOException("Repeated --ld-snp-list ID " + s);
                    result[i] = true;
                    count++;
                }
                if (count == 0) throw new IOException("Supply at least one lead ID");
            }
            pin.check();
        }
        return result;
    }

    private void table(Map<String,String> o, Map<String,Object> manifest) throws IOException {
        Map<String,Integer> ids = new HashMap<>();
        if (o.containsKey("pairs") || o.containsKey("ld-snp") || o.containsKey("ld-snp-list"))
            for (int i = 0; i < markers.size(); i++) ids.put(markers.get(i).id(),i);
        try (var report = output(dir,"plink.ld","CHR_A","BP_A","SNP_A","CHR_B","BP_B","SNP_B",config.signed() ? "R" : "R2");
             var audit = output(dir,"pair-audit.tsv","SNP_A","SNP_B","N","R","R2","STATUS")) {
            if (o.containsKey("pairs")) {
                var pin = AnalysisFileSupport.input(o,"pairs");
                manifest.put("pairs_sha256",pin.sha256());
                try (var r = FollowupSupport.textReader(pin.path())) {
                    if (!"SNP_A\tSNP_B".equals(r.readLine())) throw new IOException("--pairs requires tab-separated SNP_A and SNP_B headers");
                    long line = 1;
                    for (String s; (s = r.readLine()) != null;) {
                        line++;
                        String[] fields = s.split("\t",-1);
                        if (fields.length != 2) throw new IOException("Expected two IDs on --pairs line " + line);
                        int i = index(ids,fields[0]), j = index(ids,fields[1]);
                        String reason = excluded(i,j);
                        if (reason != null) {
                            audit.printRecord(fields[0],fields[1],"NA","NA","NA",reason);
                            counts.merge(reason,1L,Long::sum);
                        } else emit(i,j,report,audit);
                    }
                    if (line == 1) throw new IOException("Supply at least one variant pair");
                }
                pin.check();
                return;
            }
            boolean[] leads = leads(o,manifest,ids);
            for (int i = 0; i < markers.size(); i++) {
                if (leads != null && !leads[i]) continue;
                int start = i+1;
                if (leads != null) {
                    start = i;
                    while (start > 0 && excluded(i,start-1) == null) start--;
                }
                for (int j = start; j < markers.size() && excluded(i,j) == null; j++) emit(i,j,report,audit);
            }
        }
    }

    private String excluded(int i, int j) {
        Marker a = markers.get(i), b = markers.get(j);
        if (a.chr() != b.chr()) return "DIFFERENT_CHROMOSOME";
        if (Math.abs(i-j) >= config.window()) return "OUTSIDE_RANK_WINDOW";
        if (Math.abs((long)a.bp()-b.bp()) > config.maxBp()) return "OUTSIDE_BP_WINDOW";
        return null;
    }

    private void emit(int i, int j, VariantScoreAnalysis.TableWriter report,
                      VariantScoreAnalysis.TableWriter audit) throws IOException {
        Marker a = markers.get(i), b = markers.get(j);
        Pair p = compute(calls(i),calls(j));
        double r = signed(i,j,p);
        String status = p.status().name();
        if (p.status() == HardcallLd.Status.DEFINED) {
            if (passes(p)) {
                status = "PASS";
                report.printRecord(a.chr(),a.bp(),a.id(),b.chr(),b.bp(),b.id(),config.signed() ? r : p.rSquared());
                written++;
            } else status = "R2_FILTERED";
        }
        counts.merge(status,1L,Long::sum);
        audit.printRecord(a.id(),b.id(),p.pairedCalls(),r,p.rSquared(),status);
    }

    private boolean passes(Pair p) {
        double threshold = config.cutoff().doubleValue();
        if (Math.abs(p.rSquared()-threshold) > 8*Math.ulp(threshold)) return p.rSquared() > threshold;
        // Decide decimal equality from the integer sufficient statistics, before display rounding.
        BigDecimal numerator = BigDecimal.valueOf(p.covarianceNumerator()).pow(2);
        BigDecimal denominator = BigDecimal.valueOf(p.varianceNumeratorFirst())
                .multiply(BigDecimal.valueOf(p.varianceNumeratorSecond()));
        int comparison = numerator.compareTo(config.cutoff().multiply(denominator));
        return config.strict() ? comparison > 0 : comparison >= 0;
    }
}
