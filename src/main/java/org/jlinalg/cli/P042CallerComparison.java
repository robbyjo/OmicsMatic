/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

import org.jlinalg.cli.P042Vcf.Call;
import org.jlinalg.cli.P042Vcf.Key;
import org.jlinalg.cli.P042Vcf.Kind;
import org.jlinalg.sequence.SomaticPaperCriteria;
import org.jlinalg.sequence.SomaticPaperCriteria.Decision;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.P042SomaticQcCli.decimal;
import static org.jlinalg.cli.P042SomaticQcCli.identifier;

/** Compare two completed human tumour/normal call sets by literal allele, without pooling evidence. */
final class P042CallerComparison {
    private P042CallerComparison() {}

    static final String HELP = """
            p042-somatic-qc compare --pair ID --assembly BUILD --mutect2 M.vcf.gz --strelka S.vcf.gz
              [--strelka-indels I.vcf.gz] [--metrics measurements.tsv] --out NEW
              [--mutect-tumor TUMOR --mutect-normal NORMAL]
              [--strelka-tumor TUMOR --strelka-normal NORMAL]
            Confirm both inputs describe the same matched pair and assembly. Use explicit sample names.
            Supply combined Strelka calls or separate SNV and indel files. Keep all original FILTER values.
            The optional measurements TSV supplies missing metrics per allele and caller, never across callers.
            Check the reported tumor VAF <= 0.05 bound. Missing metrics remain UNASSESSABLE.
            SKIP3. Restore missing inputs. FAIL2. Check sample identity, order, alleles and measurements.
            Read WARNINGS.md, analysis-status.json and docs/literature/caller-comparison.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var opts = options(args, Set.of("pair","assembly","mutect2","strelka","strelka-indels","metrics",
                    "mutect-tumor","mutect-normal","strelka-tumor","strelka-normal","out"));
            return VariantScoreAnalysis.execute("p042-somatic-qc", "compare", Map.of("out", required(opts,"out")),
                    out, err, (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check p042-somatic-qc compare --help.");
            return 2;
        }
    }

    private static final String MUTECT = "Mutect2", STRELKA = "Strelka2";
    private static final String ID = "pair\tchrom\tpos\tref\talt";
    private static final String METRICS = ID + "\tcaller\tmq\ttumor_vaf\tpanel_af";
    private record SupplementKey(Key key, String caller) {}
    private record Metrics(BigDecimal mq, BigDecimal af, BigDecimal panel) {}
    private record Result(String filter, Decision decision) {}

    private static Map<SupplementKey,Metrics> supplements(Path path, String pair) throws IOException {
        var supplied = new HashMap<SupplementKey,Metrics>();
        try (var in = Files.newBufferedReader(path)) {
            if (!METRICS.equals(in.readLine())) throw new IOException("Expected measurements header " + METRICS);
            long line = 1;
            for (String s; (s = in.readLine()) != null;) {
                line++;
                String[] a = s.split("\t",-1);
                if (a.length != 9 || !a[0].equals(pair) || !Set.of(MUTECT, STRELKA).contains(a[5])
                        || !a[2].matches("[1-9][0-9]*"))
                    throw new IOException("Check measurements pair, caller and columns at line " + line);
                try {
                    var key = new SupplementKey(new Key(a[1], Integer.parseInt(a[2]), a[3], a[4]), a[5]);
                    var metric = new Metrics(decimal(a[6],"mq"), decimal(a[7],"tumor_vaf"), decimal(a[8],"panel_af"));
                    if (supplied.putIfAbsent(key,metric) != null)
                        throw new IOException("Duplicate measurements at line " + line);
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Check position and numeric measurements at line " + line);
                }
            }
        }
        return supplied;
    }

    private static String value(Object x) { return x == null ? "-" : x.toString(); }

    private static void prefix(BufferedWriter out, String pair, Key k) throws IOException {
        out.write(pair + "\t" + k.chrom() + "\t" + k.pos() + "\t" + k.ref() + "\t" + k.alt());
    }

    private static final class Caller {
        final String name;
        long rows, filterPass, incomplete;
        final Map<Decision,Long> counts = new EnumMap<>(Decision.class);

        Caller(String name) { this.name = name; }

        Result assess(String pair, Call call, Map<SupplementKey,Metrics> extra, BufferedWriter out) throws IOException {
            var supplied = extra.isEmpty() ? null : extra.remove(new SupplementKey(call.key(),name));
            BigDecimal af = call.af(), mq = null, panel = null;
            if (supplied != null) {
                mq = supplied.mq();
                panel = supplied.panel();
                if (af == null) af = supplied.af();
                else if (supplied.af() != null && af.compareTo(supplied.af()) != 0)
                    throw new IOException("Conflicting " + name + " tumor AF. Verify measurements against the VCF");
            }
            var a = SomaticPaperCriteria.p042ExactMetrics(call.tumorAlt(),call.normalAlt(),mq,af,panel);
            prefix(out,pair,call.key());
            out.write("\t" + name + "\t" + call.filter() + "\t" + value(call.tumorAlt()) + "\t"
                    + value(call.normalAlt()) + "\t" + value(mq) + "\t" + value(af) + "\t" + value(panel));
            for (Decision d : a.criteria().values()) out.write("\t" + d);
            out.write("\t" + a.decision() + "\n");
            rows++;
            if (call.filter().equals("PASS")) filterPass++;
            if (a.criteria().containsValue(Decision.UNASSESSABLE)) incomplete++;
            counts.merge(a.decision(),1L,Long::sum);
            return new Result(call.filter(),a.decision());
        }

        String summary() {
            return name + "\t" + rows + "\t" + filterPass + "\t" + counts.getOrDefault(Decision.PASS,0L)
                    + "\t" + counts.getOrDefault(Decision.FAIL,0L) + "\t"
                    + counts.getOrDefault(Decision.UNASSESSABLE,0L) + "\n";
        }
    }

    private static final class Overlap {
        private record Category(String first, String second) {}
        private final Map<Category,Long> matrix = new LinkedHashMap<>();
        long both, bothPass, disagreement;

        void write(BufferedWriter out, String pair, Key key, Result m, Result s) throws IOException {
            String presence = m == null ? "STRELKA2_ONLY" : s == null ? "MUTECT2_ONLY" : "BOTH";
            if (m != null && s != null) {
                both++;
                if (m.filter().equals("PASS") && s.filter().equals("PASS")) bothPass++;
                if (m.decision() != s.decision()) disagreement++;
            }
            String first = m == null ? "-" : m.decision().name();
            String second = s == null ? "-" : s.decision().name();
            matrix.merge(new Category(first,second),1L,Long::sum);
            prefix(out,pair,key);
            out.write("\t" + presence + "\t" + (m == null ? "-" : m.filter())
                    + "\t" + (s == null ? "-" : s.filter()) + "\t" + first + "\t" + second + "\n");
        }

        void report(Path dir) throws IOException {
            try (var out = Files.newBufferedWriter(dir.resolve("concordance.tsv"))) {
                out.write("mutect2_decision\tstrelka2_decision\talleles\n");
                for (var row : matrix.entrySet())
                    out.write(row.getKey().first() + "\t" + row.getKey().second() + "\t" + row.getValue() + "\n");
            }
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        String pair = required(opts,"pair"), assembly = required(opts,"assembly");
        if (!identifier(pair) || !identifier(assembly))
            throw new IOException("Use nonempty pair and assembly labels without spaces");
        var files = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        for (String key : List.of("mutect2","strelka","strelka-indels","metrics")) {
            if (!opts.containsKey(key) && !key.equals("mutect2") && !key.equals("strelka")) continue;
            Path p = Path.of(required(opts,key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(p) || !Files.isReadable(p))
                throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " file");
            var pin = AnalysisFileSupport.Pin.read(p);
            for (var other : files.values()) if (other.sha256().equals(pin.sha256()))
                throw new IOException("Use distinct original inputs for each file");
            files.put(key,pin);
            meta.put(key + "_sha256",pin.sha256());
        }
        meta.put("study","P042");
        meta.put("declared_assembly",assembly);
        meta.put("allele_matching","Exact CHROM POS REF ALT. No normalization or cross-caller pooling");
        String mt = opts.getOrDefault("mutect-tumor","TUMOR"), mn = opts.getOrDefault("mutect-normal","NORMAL");
        String st = opts.getOrDefault("strelka-tumor","TUMOR"), sn = opts.getOrDefault("strelka-normal","NORMAL");
        if (mt.equals("NORMAL") || mn.equals("TUMOR") || st.equals("NORMAL") || sn.equals("TUMOR"))
            throw new IOException("Check the tumor and normal sample roles");
        meta.put("mutect2_sample_roles",Map.of("tumor",mt,"normal",mn));
        meta.put("strelka2_sample_roles",Map.of("tumor",st,"normal",sn));
        var extra = files.containsKey("metrics") ? supplements(files.get("metrics").path(),pair)
                : new HashMap<SupplementKey,Metrics>();
        meta.put("measurements_rows",extra.size());
        var m = new Caller(MUTECT);
        var s = new Caller(STRELKA);
        var overlap = new Overlap();
        // Index Mutect2 alleles, then stream Strelka records once.
        var pending = new LinkedHashMap<Key,Result>();
        try (var detail = Files.newBufferedWriter(dir.resolve("decisions.tsv"));
             var pairs = Files.newBufferedWriter(dir.resolve("comparison.tsv"))) {
            detail.write(ID + "\tcaller\tfilter\ttumor_alt\tnormal_alt\tmq\ttumor_vaf\tpanel_af"
                    + "\ttumor_alt_check\tnormal_alt_check\tmq_check\ttumor_vaf_check\tpanel_af_check\tdecision\n");
            pairs.write(ID + "\tpresence\tmutect2_filter\tstrelka2_filter\tmutect2_decision\tstrelka2_decision\n");
            P042Vcf.read(files.get("mutect2").path(),Kind.MUTECT2,mt,mn,call ->
                    pending.put(call.key(),m.assess(pair,call,extra,detail)));
            P042Vcf.Sink consume = call -> overlap.write(pairs,pair,call.key(),pending.remove(call.key()),
                    s.assess(pair,call,extra,detail));
            var indels = files.get("strelka-indels");
            P042Vcf.read(files.get("strelka").path(),indels == null ? Kind.STRELKA : Kind.SNV,st,sn,consume);
            if (indels != null) P042Vcf.read(indels.path(),Kind.INDEL,st,sn,consume);
            for (var entry : pending.entrySet()) overlap.write(pairs,pair,entry.getKey(),entry.getValue(),null);
        }
        if (!extra.isEmpty()) throw new IOException("Unmatched measurements. Check the pair, allele and caller");
        overlap.report(dir);
        Files.writeString(dir.resolve("summary.tsv"),"caller\trows\tfilter_pass\tpass\tfail\tunassessable\n"
                + m.summary() + s.summary());
        for (var pin : files.values()) {
            pin.check();
            if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Input changed during comparison");
        }
        meta.put("mutect2_alleles",m.rows);
        meta.put("strelka2_alleles",s.rows);
        meta.put("shared_alleles",overlap.both);
        meta.put("both_filter_pass",overlap.bothPass);
        meta.put("shared_different_decisions",overlap.disagreement);
        meta.put("unique_alleles",m.rows + s.rows - overlap.both);
        if (overlap.both == 0) warnings.add("NO_RESULT. No paired alleles. Verify sample roles, assembly, contig names and representation.");
        if (m.incomplete + s.incomplete > 0) warnings.add("Missing evidence on " + (m.incomplete + s.incomplete)
                + " rows. Supply measured values with --metrics where available. Any known failure overrides missing evidence.");
        warnings.add("Verify tumor VAF <= 0.05 against P042. Mutect2 uses reported tumor FORMAT AF. "
                + "Strelka counts are tier 1. No VAF, mapping quality or panel frequency is inferred from counts or INFO.");
        warnings.add("Review " + overlap.disagreement + " different decisions among " + overlap.both
                + " shared alleles. Original FILTER and assessment are separate. A dash in comparison.tsv means absent from that file.");
        warnings.add("CancerVision execution is skipped. Confirm both files describe the same pair and build. "
                + "Keep results private. No consensus, clinical interpretation or validation of the original calls.");
    }
}
