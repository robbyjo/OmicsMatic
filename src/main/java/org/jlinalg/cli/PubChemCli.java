/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class PubChemCli {
    private PubChemCli() {}
    private static final String HELP = """
            pubchem --input DATA.tsv --reference DIR|live --mass monoisotopic|exact|average --ppm 5 --out NEW
              Supply row_id, cid, name, formula, mass. Use NA for missing measurements.
              DIR requires properties.json and synonyms.json from PubChem PUG REST.
              Only live sends numeric CIDs to PubChem. Add --snapshot true to save records/.
              --taxonomy true reads taxonomy/CID.json from PUG View or requests up to 32 live CIDs.
              Check WARNINGS.md and audit.tsv. Select the mass definition and tolerance explicitly.
              Associations alone cannot establish the origin or identity of a sample.
              SKIP3 missing file or unavailable service. FAIL2 invalid data. See docs/literature/pubchem.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "reference", "mass", "ppm", "out", "taxonomy", "snapshot"));
            return VariantScoreAnalysis.execute("PubChem", "audit", opts, out, err,
                    (dir, meta, warnings) -> audit(opts, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pubchem --help.");
            return 2;
        }
    }

    private static final String NA = "NA";
    private static final Pattern SPACE = Pattern.compile("(?U)\\s+");
    private record Observation(String key, String cid, String name, String formula, BigDecimal mass) {}

    private static boolean absent(String s) { return SPACE.matcher(s).replaceAll("").isEmpty() || s.equals(NA); }
    private static String name(String s) { return SPACE.matcher(s).replaceAll(" ").strip().toLowerCase(Locale.ROOT); }
    private static String formula(String s) { return SPACE.matcher(s).replaceAll(""); }

    private static BigDecimal number(String text, String field, boolean zero) throws IOException {
        try {
            var x = new BigDecimal(text);
            if (x.signum() < 0 || (!zero && x.signum() == 0) || Math.abs((long)x.scale()) > 100 || x.precision() > 100)
                throw new NumberFormatException();
            return x;
        } catch (NumberFormatException ex) {
            throw new IOException("Use a finite " + (zero ? "nonnegative" : "positive") + " decimal for " + field);
        }
    }

    private static List<Observation> read(Pin file) throws IOException {
        var rows = new ArrayList<Observation>();
        var keys = new HashSet<String>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        try (var table = open(file.path(), format, "row_id", "cid", "name", "formula", "mass")) {
            for (var row : table) {
                String key = field(row, "row_id");
                if (!keys.add(key)) throw new IOException("Duplicate row_id " + key);
                String mass = row.get("mass");
                rows.add(new Observation(key, row.get("cid"), row.get("name"), row.get("formula"),
                        absent(mass) ? null : number(mass, "mass in row " + key, false)));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply at least one measurement");
        file.check();
        return rows;
    }

    private static String value(JsonObject obj, String key) throws IOException {
        if (obj == null || !obj.has(key)) return NA;
        var el = obj.get(key);
        if (!el.isJsonPrimitive() || el.getAsJsonPrimitive().isBoolean() || el.getAsString().isBlank())
            throw new IOException("Malformed PubChem field " + key);
        return el.getAsString();
    }

    private static String basis(String observed, JsonObject item, List<String> aliases) throws IOException {
        if (item == null || absent(observed) || name(observed).isEmpty()) return NA;
        String target = name(observed);
        for (var field : List.of("Title", "IUPACName")) {
            var ref = value(item, field);
            if (!absent(ref) && name(ref).equals(target)) return field;
        }
        if (aliases == null) return NA;
        for (String alias : aliases) if (name(alias).equals(target)) return "Synonym";
        return "NONE";
    }

    private static void audit(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        String key = switch (required(opts, "mass")) {
            case "monoisotopic" -> "MonoisotopicMass";
            case "exact" -> "ExactMass";
            case "average" -> "MolecularWeight";
            default -> throw new IOException("Select --mass monoisotopic, exact or average");
        };
        var tolerance = number(required(opts, "ppm"), "--ppm", true);
        boolean taxonomy = bool(opts, "taxonomy", false);
        var records = new PubChemRecords(required(opts, "reference"), bool(opts, "snapshot", false) ? dir.resolve("records") : null);
        var file = input(opts, "input");
        var rows = read(file);
        var ids = rows.stream().map(Observation::cid).filter(PubChemRecords::valid).distinct().toList();
        records.read(ids, taxonomy, meta);
        var counts = new TreeMap<String,Integer>();
        try (var tab = output(dir, "audit.tsv", "row_id", "cid", "status", "name_match", "formula_match",
                "mass_match", "mass_ppm", "name_basis", "title", "reference_formula", "mass_field", "reference_mass")) {
            for (var row : rows) {
                var obj = records.property(row.cid());
                String refFormula = value(obj, "MolecularFormula");
                String refMass = value(obj, key);
                String basis = basis(row.name(), obj, records.aliases(row.cid()));
                String nm = basis.equals(NA) ? NA : Boolean.toString(!basis.equals("NONE"));
                String fm = absent(row.formula()) || absent(refFormula) ? NA
                        : Boolean.toString(formula(row.formula()).equals(formula(refFormula)));
                String mm = NA, ppm = NA;
                if (!absent(refMass)) {
                    var ref = number(refMass, key + " for CID " + row.cid(), false);
                    if (row.mass() != null) {
                        var diff = row.mass().subtract(ref).movePointRight(6);
                        mm = Boolean.toString(diff.abs().compareTo(ref.multiply(tolerance)) <= 0);
                        ppm = diff.divide(ref, MathContext.DECIMAL128).stripTrailingZeros().toPlainString();
                    }
                }
                var checks = List.of(nm, fm, mm);
                String status = !PubChemRecords.valid(row.cid()) ? "INVALID_CID" : obj == null ? "NO_RECORD"
                        : checks.contains("false") ? "REVIEW" : checks.contains(NA) ? "INCOMPLETE" : "MATCH";
                tab.printRecord(row.key(), row.cid(), status, nm, fm, mm, ppm, basis, value(obj, "Title"), refFormula, key, refMass);
                counts.merge(status, 1, Integer::sum);
            }
        }
        meta.put("input_sha256", file.sha256());
        meta.put("distinct_valid_cids", ids.size());
        meta.put("row_counts", counts);
        var actions = Map.of("REVIEW", "Verify the original assignment, spelling, formula, mass type and tolerance.",
                "INVALID_CID", "Check the original CID for stray characters. No lookup was attempted for this spelling.",
                "INCOMPLETE", "Check missing measurements and reference fields.",
                "NO_RECORD", "Verify the CID and reference coverage before interpreting this row.");
        counts.forEach((status, n) -> {
            if (actions.containsKey(status)) warnings.add(status + " in " + n + " audit.tsv rows. " + actions.get(status));
        });
        if (taxonomy) writeTaxonomy(dir, records, warnings);
    }

    private static void writeTaxonomy(Path dir, PubChemRecords records, List<String> warnings) throws IOException {
        try (var table = output(dir, "taxonomy.tsv", "cid", "has_section", "external_table", "source_count", "linked_examples");
             var sources = output(dir, "sources.tsv", "cid", "reference", "name", "source_id", "url");
             var links = output(dir, "organisms.tsv", "cid", "reference", "taxid", "name", "url")) {
            for (var entry : records.taxonomy().entrySet()) {
                String id = entry.getKey();
                var review = entry.getValue();
                table.printRecord(id, review.hasSection(), review.externalTable(), review.sources().size(), review.organisms().size());
                for (var source : review.sources())
                    sources.printRecord(id, source.number(), source.name(), source.id(), source.url());
                for (var org : review.organisms())
                    links.printRecord(id, org.number(), org.taxid(), org.name(), org.url());
            }
        }
        warnings.add("TAXONOMY. Review sources.tsv and the full PubChem Taxonomy tables manually. "
                + "organisms.tsv contains linked description examples only. Missing links cannot establish absence. "
                + "An association cannot establish the origin of a sample.");
    }
}
