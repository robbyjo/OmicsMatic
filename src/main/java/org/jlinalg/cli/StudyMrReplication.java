/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.mr.HarmonizedInstrument;
import org.jlinalg.mr.MendelianRandomization;
import org.jlinalg.mr.MrEstimate;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two stages of cell-specific MR on pre-clumped, aligned summary data. */
final class StudyMrReplication {
    private StudyMrReplication() {}
    static final double FDR = .05;
    static final BigDecimal H4 = new BigDecimal("0.8");
    private static final BigDecimal EXPOSURE_P = new BigDecimal("1e-5");
    static final String[] HEADER = ("stage outcome cell gene snp exposure_ea exposure_oa outcome_ea outcome_oa "
            + "bx sx by sy px orientation").split(" ");
    static final String[] SIGNALS = "outcome cell gene source_cell signal pph4".split(" ");

    record Key(String outcome, String cell, String gene) {}
    record Test(boolean replication, Key key) {
        String stage() { return replication ? "replication" : "discovery"; }
    }
    private record Family(boolean replication, String outcome, String cell) {}
    record Report(String method, int n, double b, double se, double p, double q) {}
    record Signal(String sourceCell, String id, BigDecimal probability) {}
    private static final class Group {
        final Set<String> ids = new HashSet<>();
        final List<HarmonizedInstrument> kept = new ArrayList<>();
    }

    final Map<String,String> mapping = new LinkedHashMap<>();
    final Map<Test,Report> reports = new LinkedHashMap<>();
    final Map<Test,Report> fits = new LinkedHashMap<>();
    final Map<Key,List<Signal>> signals = new LinkedHashMap<>();
    private final Map<Test,Group> groups = new LinkedHashMap<>();
    private final Map<String,Integer> exclusions = new TreeMap<>();
    private VariantScoreAnalysis.TableWriter ledger;
    private int supplied, retained, alignedPalindromes;

    static void run(Pin pin, Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var study = new StudyMrReplication();
        String source = opts.getOrDefault("source", "");
        try (var writer = output(dir, "instruments.tsv", (String.join(" ", HEADER)+" disposition").split(" "))) {
            study.ledger = writer;
            switch (source) {
                case "r053" -> {
                    if (opts.containsKey("map") || opts.containsKey("signals"))
                        throw new IOException("R053 includes its cell mapping and reported posteriors");
                    if (!StudyMrWorkbook.SHA.equals(pin.sha256()))
                        throw new IOException("Restore the original R053 mmc2.xlsx or use --source tables with your own inputs");
                    StudyMrWorkbook.read(pin.path(), study);
                    meta.put("study", "R053, 10.1016/j.ajhg.2025.06.001, Tables S1-S9");
                }
                case "tables" -> study.read(pin.path(), opts, meta);
                default -> throw new IOException("Choose --source r053 or --source tables");
            }
        }
        checkDigest(pin);
        study.fit(dir, warnings);
        meta.put("input_rows", study.supplied);
        meta.put("used", study.retained);
        meta.put("exclusion_patterns", study.exclusions);
        meta.put("adjustment", "Benjamini-Hochberg per stage, outcome and cell across estimable genes");
        meta.put("source", source);
        if (!study.exclusions.isEmpty())
            warnings.add("EXCLUDED " + (study.supplied-study.retained) + " instrument rows. Check disposition in instruments.tsv before using the results.");
        if (study.alignedPalindromes > 0)
            warnings.add("ALIGNED PALINDROMES (" + study.alignedPalindromes + "). Confirm orientation independently. The aligned mode trusts both allele labels.");
        StudyMrLinks.write(study, dir, meta, warnings);
    }

    private static void checkDigest(Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("An input changed during analysis");
    }

    private static String label(String value) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonempty identifiers without padding or control characters");
        return value;
    }

    private static CSVParser open(Path file, String... required) throws IOException {
        // TDF normally trims unquoted fields, silently joining padded keys to different cells or genes.
        var parser = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                .setHeader().setSkipHeaderRecord(true).get().parse(FollowupSupport.textReader(file));
        var header = parser.getHeaderNames();
        if (new HashSet<>(header).size() != header.size() || !header.containsAll(List.of(required))) {
            parser.close();
            throw new IOException("Supply unique TSV headers including " + Arrays.toString(required));
        }
        return parser;
    }

    private void read(Path file, Map<String,String> opts, Map<String,Object> meta) throws IOException {
        if (!opts.containsKey("map")) throw new VariantScoreAnalysis.Unavailable("Supply --map with the fine and broad cell labels");
        var map = input(opts, "map");
        try (var rows = open(map.path(), "fine", "broad")) {
            for (var r : rows)
                if (mapping.put(label(field(r,"fine")), label(field(r,"broad"))) != null)
                    throw new IOException("Duplicate fine cell type in --map");
        }
        if (mapping.isEmpty()) throw new IOException("Provide at least one cell mapping");
        checkDigest(map);
        meta.put("cell_map_sha256", map.sha256());
        try (var rows = open(file, HEADER)) {
            for (var r : rows) {
                boolean replication = switch (field(r,"stage")) {
                    case "discovery" -> false;
                    case "replication" -> true;
                    default -> throw new IOException("Set stage to discovery or replication");
                };
                Key key = new Key(label(field(r,"outcome")), label(field(r,"cell")), label(field(r,"gene")));
                add(replication, key, label(field(r,"snp")), field(r,"exposure_ea"), field(r,"exposure_oa"),
                        field(r,"outcome_ea"), field(r,"outcome_oa"), field(r,"bx"), field(r,"sx"),
                        field(r,"by"), field(r,"sy"), field(r,"px"), field(r,"orientation"));
            }
        }
        if (opts.containsKey("signals")) {
            var posterior = input(opts,"signals");
            try (var rows = open(posterior.path(), SIGNALS)) {
                for (var r : rows) {
                    var key = new Key(label(field(r,"outcome")), label(field(r,"cell")), label(field(r,"gene")));
                    signal(key, label(field(r,"source_cell")), label(field(r,"signal")), field(r,"pph4"));
                }
            }
            checkDigest(posterior);
            meta.put("signals_sha256", posterior.sha256());
        }
    }

    private static double number(String text, String column) throws IOException {
        if (text.length() <= 128 && text.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?")) {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value) && (value != 0 || new java.math.BigDecimal(text).signum() == 0)) return value;
        }
        throw new IOException("Require a finite decimal in " + column);
    }

    private static BigDecimal probability(String text, String column) throws IOException {
        number(text,column);
        var p = new BigDecimal(text);
        if (p.signum() < 0 || p.compareTo(BigDecimal.ONE) > 0) throw new IOException("Require " + column + " in [0,1]");
        return p;
    }

    void signal(Key key, String cell, String id, String text) throws IOException {
        var p = probability(text,"pph4");
        var values = signals.computeIfAbsent(key, k -> new ArrayList<>());
        for (var s : values) {
            if (s.id.equals(id)) throw new IOException("Duplicate signal in a colocalization group");
            if (!s.sourceCell.equals(cell)) throw new IOException("Inconsistent source_cell in a colocalization group");
        }
        values.add(new Signal(cell,id,p));
    }

    void add(boolean replication, Key key, String snp, String ea, String oa, String outcomeEa, String outcomeOa,
             String x, String sx, String y, String sy, String px, String orientation) throws IOException {
        var test = new Test(replication, key);
        supplied++;
        if (replication ? !mapping.containsValue(key.cell) : !mapping.containsKey(key.cell))
            throw new IOException("Unknown " + test.stage() + " cell at instrument " + supplied);
        if (!ea.matches("[ACGT]") || !oa.matches("[ACGT]") || ea.equals(oa)
                || !ea.equals(outcomeEa) || !oa.equals(outcomeOa))
            throw new IOException("Require aligned biallelic SNP labels at instrument " + supplied + ". Harmonize outside this command");
        if (!orientation.equals("aligned") && !orientation.equals("effect_only"))
            throw new IOException("Set orientation to aligned or effect_only");
        var group = groups.computeIfAbsent(test, k -> new Group());
        if (!group.ids.add(snp)) throw new IOException("Duplicate SNP within a stage, outcome, cell and gene");
        double b = number(x,"bx"), effect = number(y,"by"), error = number(sy,"sy");
        var p = probability(px,"px");
        boolean missing = sx.equals("-");
        double se = missing ? Double.NaN : number(sx,"sx");
        if (error <= 0 || !missing && se <= 0 || b == 0)
            throw new IOException("Check instrument " + supplied + ". Require px in [0,1], nonzero bx and positive standard errors");
        boolean palindrome = switch (ea + oa) {
            case "AT","TA","CG","GC" -> true;
            default -> false;
        };
        var why = new ArrayList<String>(3);
        if (p.compareTo(EXPOSURE_P) >= 0) why.add("EXPOSURE_P");
        if (palindrome && orientation.equals("effect_only")) why.add("PALINDROME");
        if (missing) why.add("MISSING_SX");
        String disposition = why.isEmpty() ? "USED" : String.join(",", why);
        ledger.printRecord(test.stage(), key.outcome, key.cell, key.gene, snp, ea, oa, outcomeEa, outcomeOa,
                x, sx, y, sy, px, orientation, disposition);
        if (!why.isEmpty()) {
            exclusions.merge(disposition, 1, Integer::sum);
            return;
        }
        group.kept.add(new HarmonizedInstrument(snp,ea,oa,b,se,effect,error,Double.NaN,Double.NaN,false,false));
        if (palindrome) alignedPalindromes++;
        retained++;
    }

    private void fit(Path dir, List<String> warnings) throws IOException {
        Map<Family,Map<String,Double>> raw = new LinkedHashMap<>();
        Map<Test,MrEstimate> estimates = new LinkedHashMap<>();
        try (var excluded = output(dir,"unestimated.tsv","stage","outcome","cell","gene","input_snps","reason")) {
            for (var entry : groups.entrySet()) {
                Test t = entry.getKey();
                Key k = t.key;
                List<HarmonizedInstrument> used = entry.getValue().kept;
                if (used.isEmpty()) {
                    excluded.printRecord(t.stage(),k.outcome,k.cell,k.gene,entry.getValue().ids.size(),"NO_ELIGIBLE_INSTRUMENTS");
                    continue;
                }
                MrEstimate e = used.size() == 1 ? MendelianRandomization.waldRatio(used.get(0),.95)
                        : MendelianRandomization.ivw(used,true,.95);
                if (!Double.isFinite(e.estimate()) || !Double.isFinite(e.standardError()) || e.standardError() <= 0
                        || !(e.pValue() > 0 && e.pValue() <= 1))
                    throw new IOException("MR estimate or tail outside numeric range. Check effects and errors before BH correction");
                estimates.put(t,e);
                var family = new Family(t.replication,k.outcome,k.cell);
                raw.computeIfAbsent(family, key -> new LinkedHashMap<>()).put(k.gene,e.pValue());
            }
        }
        if (estimates.isEmpty()) warnings.add("NO_RESULT. No instruments passed the input rules. Check unestimated.tsv.");
        if (!reports.isEmpty() && !reports.keySet().equals(estimates.keySet()))
            throw new IOException("The estimable keys differ from Tables S4-S6 or S8");
        var adjusted = new HashMap<Family,Map<String,Double>>();
        raw.forEach((f,values) -> adjusted.put(f,StudyMrMultiplicity.adjust(values,values.size(),"BH")));
        int differences = 0;
        try (var table = output(dir, "estimates.tsv", "stage","outcome","cell","gene","input_snps","nsnp","method",
                "beta","se","p","family_size","q","significant","reported_beta","reported_se","reported_p","reported_q","audit")) {
            for (var entry : estimates.entrySet()) {
                Test t = entry.getKey();
                Key k = t.key;
                MrEstimate e = entry.getValue();
                var family = adjusted.get(new Family(t.replication,k.outcome,k.cell));
                int n = e.instrumentCount();
                String method = n == 1 ? "Wald ratio" : "Inverse variance weighted";
                var r = new Report(method,n,e.estimate(),e.standardError(),e.pValue(),family.get(k.gene));
                fits.put(t,r);
                Report ref = reports.get(t);
                String audit = "NO_REFERENCE";
                if (ref != null) {
                    boolean ok = n == ref.n && method.equals(ref.method) && close(r.b,ref.b) && close(r.se,ref.se)
                            && close(r.p,ref.p) && close(r.q,ref.q) && (r.q < FDR) == (ref.q < FDR);
                    audit = ok ? "MATCH" : "DIFFERENCE";
                    if (!ok) differences++;
                }
                table.printRecord(t.stage(), k.outcome, k.cell, k.gene, groups.get(t).ids.size(), n, method, r.b,
                        r.se, r.p, family.size(), r.q, r.q < FDR, ref == null ? "NA" : ref.b, ref == null ? "NA" : ref.se,
                        ref == null ? "NA" : ref.p, ref == null ? "NA" : ref.q, audit);
            }
        }
        if (differences > 0) warnings.add("DIFFERENCE (" + differences + "). Check estimates.tsv against the published tables before using the recalculated selection.");
    }

    private static boolean close(double x, double y) {
        return Math.abs(x - y) <= 1e-10 * Math.max(Math.abs(y), 1e-12);
    }
}
