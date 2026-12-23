/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.time.LocalDate;
import java.time.format.DateTimeParseException;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Unrestricted DeepPheWAS phenotypes from prepared hospital and mortality records. */
final class DeepPhewasCli {
    private DeepPhewasCli() {}
    private static final Set<String> OPTIONS = Set.of("input", "roster", "map", "definitions",
            "phecodes", "min-records", "out");
    private static final String HELP = """
            phewas deep --input events.tsv --roster people.tsv --map phecode_map_rollup_ICD10.gz
                --definitions phecode_definitions.gz --phecodes 250.2,250 --out NEW [--min-records 1]
            Use prepared eid,code,date,source TSV events and a unique eid TSV roster.
            Sources are ICD10_1, ICD10_2 and MD. Codes are matched exactly.
            Supply the DeepPheWAS ICD10,PHECODE CSV and unrestricted numeric targets from its definition TSV.
            Tables may be gzipped. The default treats every positive package count as a case.
            --min-records 2 requires two source rows per target. See docs/literature/deepphewas.md.
            Missing files or no observed target return SKIP3. Invalid inputs return FAIL2.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.equals(args, new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("PheWAS", "deep", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See phewas deep --help.");
            return 2;
        }
    }

    private static BigDecimal numeric(String s) throws IOException {
        if (!s.matches("[0-9]+(?:\\.[0-9]+)?"))
            throw new IOException("Use plain nonnegative numeric phecodes and exclusion bounds");
        return new BigDecimal(s).stripTrailingZeros();
    }

    private record Interval(BigDecimal lo, BigDecimal hi) {
        boolean contains(BigDecimal x) { return lo.compareTo(x) <= 0 && x.compareTo(hi) <= 0; }
    }

    private static final class Counts {
        long joined, records;
        LocalDate first;
        void add(int n, LocalDate date) {
            joined += n;
            records++;
            if (first == null || first.isAfter(date)) first = date;
        }
    }

    private static final class Target {
        final BigDecimal code;
        final List<Interval> exclusions = new ArrayList<>();
        final BitSet excluded = new BitSet();
        final Map<Integer, Counts> counts = new HashMap<>();
        Target(BigDecimal code) { this.code = code; }
    }

    private static Collection<Target> targets(Path definitions, String selected) throws IOException {
        var targets = new LinkedHashMap<BigDecimal, Target>();
        for (String token : selected.split(",", -1)) {
            BigDecimal key = numeric(token);
            if (key.signum() == 0 || targets.put(key, new Target(key)) != null)
                throw new IOException("Specify distinct positive --phecodes");
        }
        try (var table = open(definitions, "phecode", "sex_num", "l1", "u1", "l2", "u2", "l3", "u3")) {
            for (var r : table) {
                Target t = targets.get(numeric(field(r, "phecode")));
                if (t == null) continue;
                if (!t.exclusions.isEmpty()) throw new IOException("Repeated target definition " + t.code);
                if (!r.get("sex_num").isEmpty() && !r.get("sex_num").equals("NA"))
                    throw new IOException("Remove sex-specific target " + t.code + " from --phecodes");
                for (int i = 1; i <= 3; i++) {
                    var lo = numeric(field(r, "l" + i));
                    var hi = numeric(field(r, "u" + i));
                    if (lo.compareTo(hi) > 0) throw new IOException("Reversed exclusion range for " + t.code);
                    t.exclusions.add(new Interval(lo, hi));
                }
            }
        }
        for (Target t : targets.values()) if (t.exclusions.isEmpty())
            throw new IOException("Supply a definition for target " + t.code.toPlainString());
        return targets.values();
    }

    // A zero multiplicity marks a control exclusion. Cache affected targets once per mapped code.
    private record Effect(Target target, int multiplicity) {}
    private static Map<String,List<Effect>> effects(Path map, Collection<Target> targets) throws IOException {
        var csv = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get();
        var links = new HashMap<String,Map<BigDecimal,Integer>>();
        try (var table = csv.parse(FollowupSupport.textReader(map))) {
            var names = table.getHeaderNames();
            if (new HashSet<>(names).size() != names.size() || !names.containsAll(List.of("ICD10", "PHECODE")))
                throw new IOException("Supply a CSV map with unique columns ICD10,PHECODE");
            for (var row : table) {
                String key = field(row, "ICD10");
                BigDecimal x = numeric(field(row, "PHECODE"));
                if (x.signum() == 0) throw new IOException("Map phecodes must be positive");
                links.computeIfAbsent(key, k -> new HashMap<>()).merge(x, 1, Math::addExact);
            }
        }
        if (links.isEmpty()) throw new IOException("Supply a nonempty ICD10 map");
        var cached = new HashMap<BigDecimal,List<Target>>();
        var effects = new HashMap<String,List<Effect>>();
        links.forEach((key, matches) -> {
            var list = new ArrayList<Effect>();
            matches.forEach((x, n) -> {
                var affected = cached.computeIfAbsent(x, value -> targets.stream()
                        .filter(t -> value.equals(t.code) || t.exclusions.stream().anyMatch(i -> i.contains(value)))
                        .toList());
                for (Target t : affected) list.add(new Effect(t, x.equals(t.code) ? n : 0));
            });
            effects.put(key, list);
        });
        return effects;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        int min = FollowupSupport.integer(opts, "min-records", 1, 1, Integer.MAX_VALUE);
        String selected = FollowupSupport.required(opts, "phecodes");
        var pins = new LinkedHashMap<String, Pin>();
        var hashes = new LinkedHashMap<String, String>();
        for (String key : List.of("input", "roster", "definitions", "map")) {
            Pin pin = input(opts, key);
            pins.put(key, pin);
            hashes.put(key, pin.sha256());
        }
        manifest.put("input_sha256", hashes);
        manifest.put("min_records", min);
        var subjects = new LinkedHashMap<String,Integer>();
        try (var table = open(pins.get("roster").path(), "eid")) {
            for (var row : table) {
                String id = field(row, "eid");
                if (id.equals("NA") || subjects.putIfAbsent(id, subjects.size()) != null)
                    throw new IOException("Use unique nonmissing roster identifiers");
            }
        }
        if (subjects.isEmpty()) throw new IOException("Supply a nonempty roster");
        var targets = targets(pins.get("definitions").path(), selected);
        var index = effects(pins.get("map").path(), targets);
        long inputRows = 0, other = 0, missing = 0, unmapped = 0, mapped = 0;
        var sources = Set.of("ICD10_1", "ICD10_2", "MD");
        try (var table = open(pins.get("input").path(), "eid", "code", "date", "source")) {
            for (var r : table) {
                inputRows++;
                if (!sources.contains(field(r, "source"))) { other++; continue; }
                if (absent(r.get("eid")) || absent(r.get("date")) || absent(r.get("code"))) {
                    missing++;
                    continue;
                }
                Integer person = subjects.get(r.get("eid"));
                if (person == null) throw new IOException("Event outside the roster at row " + r.getRecordNumber());
                LocalDate date;
                try { date = LocalDate.parse(r.get("date")); }
                catch (DateTimeParseException ex) {
                    throw new IOException("Expected a valid ISO date YYYY-MM-DD at row " + r.getRecordNumber());
                }
                var effects = index.get(r.get("code"));
                if (effects == null) { unmapped++; continue; }
                mapped++;
                for (var effect : effects) {
                    var t = effect.target;
                    if (effect.multiplicity == 0) t.excluded.set(person);
                    else t.counts.computeIfAbsent(person, k -> new Counts()).add(effect.multiplicity, date);
                }
            }
        }
        for (var pin : pins.values()) pin.check();
        manifest.put("event_counts", Map.of("rows", inputRows, "outside_sources", other,
                "missing", missing, "unmapped", unmapped, "mapped", mapped));
        if (other + missing + unmapped > 0) warnings.add("WARNING. Ignored " + other + " other-source rows, "
                + missing + " incomplete rows and " + unmapped + " unmapped rows. Check source labels, dates and exact ICD10 codes.");
        if (min > 1) warnings.add("WARNING. Classification requires " + min + " source rows. Review below_threshold "
                + "before analysis. Repeated source rows count separately. Package counts preserve duplicate map links.");
        write(dir, subjects, targets, min, warnings);
    }

    private static void write(Path dir, Map<String,Integer> subjects, Collection<Target> targets,
                              int min, List<String> warnings) throws IOException {
        boolean any = false;
        try (var result = VariantScoreAnalysis.output(dir, "phenotypes.tsv",
                    "phecode", "eid", "package_count", "earliest_date", "source_records", "classification");
             var totals = VariantScoreAnalysis.output(dir, "summary.tsv",
                    "phecode", "cases", "controls", "excluded", "below_threshold", "extra_map_matches")) {
            for (Target t : targets) {
                String code = t.code.toPlainString();
                if (t.counts.isEmpty()) {
                    warnings.add("WARNING. No observed matches for " + code + ". Check your map and inputs. Target omitted.");
                    continue;
                }
                any = true;
                long cases = 0, controls = 0, excluded = 0, below = 0, extra = 0;
                for (var person : subjects.entrySet()) {
                    Counts count = t.counts.get(person.getValue());
                    boolean omit = t.excluded.get(person.getValue());
                    String status;
                    if (count != null) {
                        extra += count.joined - count.records;
                        if (count.records >= min) { status = "case"; cases++; }
                        else { status = "below_threshold"; below++; }
                    } else if (omit) { status = "excluded"; excluded++; }
                    else { status = "control"; controls++; }
                    result.printRecord(code, person.getKey(), count == null ? (omit ? "NA" : "0") : count.joined,
                            count == null ? "NA" : count.first, count == null ? 0 : count.records, status);
                }
                totals.printRecord(code, cases, controls, excluded, below, extra);
                if (extra > 0) warnings.add("WARNING. Duplicate map links added " + extra + " matches for " + code
                        + ". Use source_records when applying a record threshold.");
            }
        }
        if (!any) throw new VariantScoreAnalysis.Unavailable("No observed target. Check --phecodes, sources and map");
    }

    private static boolean absent(String value) { return value.isEmpty() || value.equals("NA"); }
}
