/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Local ieugwasr 1.0.0 ld_clump and ld_clump_local with an explicit PLINK 1.9. */
final class IeuClump {
    private IeuClump() {}

    private static final String HELP = """
            ieugwasr clump --input FILE --bfile PREFIX --plink FILE --out NEW
              [--mode grouped|local] [--kb 10000] [--r2 0.001] [--p1 0.99] [--timeout-seconds 3600]

            Input is a tab-separated file with rsid, pval and optionally id. Use a matching
            BED/BIM/FAM prefix and the full path to PLINK 1.9. No requests go to OpenGWAS.
            grouped follows ieugwasr 1.0.0 ld_clump. It processes each id in first-seen order
            and keeps single-row groups without filtering on panel membership or significance.
            If pval is absent, p is copied or each row receives --p1. Absent id becomes 1.
            local follows ld_clump_local. It requires pval and sends all rows to PLINK together.
            Read groups.tsv, retained.tsv, excluded.tsv and WARNINGS.md. Panel absence, P-value
            thresholds and LD can all remove rows. An exclusion alone does not establish LD.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "out", "plink", "bfile",
                    "mode", "p1", "r2", "kb", "timeout-seconds"));
            return VariantScoreAnalysis.execute("ieugwasr", "clump", opts, out, err,
                    (dir, manifest, warnings) -> clump(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ieugwasr clump --help.");
            return 2;
        }
    }

    record Row(String rsid, double p, String text) {}
    record Table(String header, Map<String,List<Row>> groups, Set<String> variants) {}

    private static final Pattern DECIMAL = Pattern.compile("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private static double probability(String value, String label) {
        if (!DECIMAL.matcher(value).matches()) throw new IllegalArgumentException(label + " requires a numeric probability");
        double p = Double.parseDouble(value);
        if (p > 1) throw new IllegalArgumentException(label + " must be in [0,1]");
        if (p == 0 && new java.math.BigDecimal(value).signum() != 0)
            throw new IllegalArgumentException(label + " underflows to zero. Review the original P-values before clumping");
        return p;
    }

    static Table read(Path file, boolean grouped, double p1, List<String> warnings) throws IOException {
        var groups = new LinkedHashMap<String,List<Row>>();
        var variants = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty association table");
            var names = Arrays.asList(header.split("\t", -1));
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size())
                throw new IOException("Supply unique, nonblank column names");
            int snp = names.indexOf("rsid"), id = names.indexOf("id"), pv = names.indexOf("pval");
            if (snp < 0) throw new IOException("Missing rsid column");
            boolean addP = pv < 0;
            if (addP) {
                if (!grouped) throw new IOException("Local mode requires pval");
                pv = names.indexOf("p");
                header += "\tpval";
                warnings.add(pv < 0 ? "Missing pval and p. All rows receive --p1. Supply pval for meaningful ranking."
                        : "Missing pval. Using p instead. Check the column contains untransformed P-values.");
            }
            if (grouped && id < 0) {
                header += "\tid";
                warnings.add("No id column. All rows use the same deterministic id 1. Supply id to separate traits.");
            }
            int number = 1;
            String line;
            while ((line = in.readLine()) != null) {
                number++;
                String[] fields = line.split("\t", -1);
                if (fields.length != names.size()) throw new IOException("Wrong field count at row " + number);
                String rsid = fields[snp];
                if (rsid.equals(".") || rsid.equals("NA") || rsid.isEmpty()
                        || rsid.chars().anyMatch(c -> c <= 32 || c >= 127))
                    throw new IOException("Require a nonmissing, whitespace-free ASCII rsid at row " + number);
                String group = !grouped ? "all" : id < 0 ? "1" : fields[id];
                if (group.isBlank() || group.equals("NA") || group.equals("."))
                    throw new IOException("Missing group id at row " + number);
                String raw = pv < 0 ? Double.toString(p1) : fields[pv];
                double p = probability(raw, "P-value at row " + number);
                if (addP) line += "\t" + raw;
                if (grouped && id < 0) line += "\t1";
                groups.computeIfAbsent(group, unused -> new ArrayList<>()).add(new Row(rsid, p, line));
                variants.add(rsid);
            }
            if (groups.isEmpty()) throw new IOException("No association rows");
            return new Table(header, groups, variants);
        }
    }

    static Set<String> panel(Path bim, Set<String> variants) throws IOException {
        var found = new HashSet<String>();
        var spaces = Pattern.compile("\\s+");
        try (var in = Files.newBufferedReader(bim)) {
            String line;
            int number = 0;
            while ((line = in.readLine()) != null) {
                number++;
                String[] fields = spaces.split(line.strip());
                if (fields.length != 5 && fields.length != 6)
                    throw new IOException("Expected five or six BIM fields at row " + number);
                if (variants.contains(fields[1]) && !found.add(fields[1]))
                    throw new IOException("Ambiguous variant ID in reference panel at BIM row " + number);
            }
            if (number == 0) throw new IOException("Empty BIM reference panel");
        }
        return found;
    }

    static Set<String> leads(Path report, Set<String> candidates, Set<String> panel) throws IOException {
        var keep = new HashSet<String>();
        if (!Files.isRegularFile(report))
            throw new IOException("PLINK produced no .clumped report. Check --p1, marker IDs and reference coverage");
        try (var in = Files.newBufferedReader(report)) {
            String header = in.readLine();
            var columns = header == null ? List.<String>of() : Arrays.asList(header.strip().split("\\s+"));
            int snp = columns.indexOf("SNP");
            if (snp < 0 || snp != columns.lastIndexOf("SNP")) throw new IOException("Invalid .clumped SNP header");
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != columns.size() || !candidates.contains(fields[snp])
                        || !panel.contains(fields[snp]) || !keep.add(fields[snp]))
                    throw new IOException("Invalid, unexpected or duplicate .clumped lead. Check the panel and PLINK edition");
            }
            if (keep.isEmpty()) throw new IOException("Empty .clumped report. Check --p1, marker IDs and reference coverage");
        }
        return keep;
    }

    private static String version(Path plink, Path dir) throws Exception {
        try {
            if (!Files.isRegularFile(plink) || !Files.isExecutable(plink)) throw new IOException("Executable unavailable");
            FollowupSupport.process(List.of(plink.toString(), "--version"), dir, 30);
            String line = Files.readString(dir.resolve("external.log")).strip();
            if (!line.matches("PLINK v1\\.9.*")) throw new IOException("Unexpected version");
            return line;
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Supply an executable genetics PLINK 1.9 binary via --plink. "
                    + "Check permission to run it and avoid PuTTY plink");
        }
    }

    private record Settings(Path plink, Path prefix, int kb, double r2, double p1, int timeout) {}

    private static Set<String> local(Settings spec, Path dir, List<Row> rows,
            Set<String> candidates, Set<String> panel) throws Exception {
        try {
            try (var file = Files.newBufferedWriter(dir.resolve("input.txt"))) {
                file.write("SNP P\n");
                for (var row : rows) file.write(row.rsid + " " + row.p + "\n");
            }
            var command = List.of(spec.plink.toString(), "--bfile", spec.prefix.toString(),
                    "--clump", "input.txt", "--clump-p1", Double.toString(spec.p1),
                    "--clump-r2", Double.toString(spec.r2), "--clump-kb", Integer.toString(spec.kb),
                    "--out", "result");
            FollowupSupport.process(command, dir, spec.timeout);
            return leads(dir.resolve("result.clumped"), candidates, panel);
        } finally {
            FollowupSupport.removeTree(dir);
        }
    }

    private static void clump(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        String mode = opts.getOrDefault("mode", "grouped");
        if (!Set.of("grouped", "local").contains(mode)) throw new IOException("Choose --mode grouped or local");
        boolean grouped = mode.equals("grouped");
        var spec = new Settings(Path.of(FollowupSupport.required(opts, "plink")).toAbsolutePath().normalize(),
                Path.of(FollowupSupport.required(opts, "bfile")).toAbsolutePath().normalize(),
                FollowupSupport.integer(opts, "kb", 10000, 1, 2147483),
                probability(opts.getOrDefault("r2", "0.001"), "--r2"),
                probability(opts.getOrDefault("p1", "0.99"), "--p1"),
                FollowupSupport.integer(opts, "timeout-seconds", 3600, 1, 86400));
        var input = Path.of(FollowupSupport.required(opts, "input"));
        var table = read(input, grouped, spec.p1, warnings);
        manifest.put("ieugwasr_reference", "v1.0.0");
        manifest.put("mode", mode);
        manifest.put("clump_kb", spec.kb);
        manifest.put("clump_p", spec.p1);
        manifest.put("clump_r2", spec.r2);
        manifest.put("plink_version", version(spec.plink, dir));
        Files.delete(dir.resolve("external.log"));
        manifest.put("plink_sha256", FollowupSupport.hash(spec.plink));
        for (String part : List.of("bed", "bim", "fam")) {
            Path path = Path.of(spec.prefix + "." + part);
            if (!Files.isRegularFile(path))
                throw new VariantScoreAnalysis.Unavailable("Missing " + part + " file. Supply --bfile without its extension");
            manifest.put("panel_" + part + "_sha256", FollowupSupport.hash(path));
        }
        var present = panel(Path.of(spec.prefix + ".bim"), table.variants);
        if (!grouped && Arrays.asList(table.header.split("\t")).contains("id"))
            warnings.add("Local mode pools all rows. Choose grouped mode to process each id separately.");
        int n = 0, retained = 0, excluded = 0, absent = 0, singletons = 0, duplicates = 0, tied = 0;
        try (var keep = Files.newBufferedWriter(dir.resolve("retained.tsv"));
             var drop = Files.newBufferedWriter(dir.resolve("excluded.tsv"));
             var groups = VariantScoreAnalysis.output(dir, "groups.tsv", "ordinal", "id", "action",
                     "input_rows", "absent_from_panel", "retained_rows", "excluded_rows")) {
            keep.write(table.header + "\n");
            drop.write(table.header + "\n");
            for (var entry : table.groups.entrySet()) {
                n++;
                List<Row> rows = entry.getValue();
                boolean bypass = grouped && rows.size() == 1;
                var candidates = new HashSet<String>();
                int missing = 0, count = 0;
                double min = Double.POSITIVE_INFINITY;
                int minima = 0;
                for (var row : rows) {
                    if (!candidates.add(row.rsid)) duplicates++;
                    if (!present.contains(row.rsid)) missing++;
                    if (row.p < min) { min = row.p; minima = 1; }
                    else if (row.p == min) minima++;
                }
                if (minima > 1 && min <= spec.p1) tied++;
                if (bypass) singletons++;
                Set<String> selected;
                try {
                    selected = bypass ? candidates : local(spec, Files.createDirectory(dir.resolve("plink")), rows, candidates, present);
                } catch (IOException ex) {
                    throw new IOException("Group " + n + " failed. " + ex.getMessage(), ex);
                }
                for (var row : rows) {
                    if (selected.contains(row.rsid)) { keep.write(row.text + "\n"); count++; }
                    else drop.write(row.text + "\n");
                }
                groups.printRecord(n, entry.getKey(), bypass ? "singleton" : "plink", rows.size(),
                        missing, count, rows.size() - count);
                retained += count;
                excluded += rows.size() - count;
                absent += missing;
            }
        }
        if (!FollowupSupport.hash(spec.plink).equals(manifest.get("plink_sha256")))
            throw new IOException("PLINK changed during clumping. Retry with a stable executable");
        manifest.put("groups", n);
        manifest.put("retained_rows", retained);
        manifest.put("excluded_rows", excluded);
        if (singletons > 0) warnings.add(singletons + " singleton groups bypassed PLINK. Confirm panel coverage and P-values separately.");
        if (absent > 0) warnings.add(absent + " rows absent from the panel. Check ancestry, build and IDs against groups.tsv.");
        if (duplicates > 0) warnings.add(duplicates + " repeated rsid rows within groups. All occurrences of a selected ID are retained. Check duplicates before MR.");
        if (tied > 0) warnings.add(tied + " groups have tied minimum P-values at or below --p1. Review rounding or underflow before interpreting leads.");
        if (excluded > 0) warnings.add(excluded + " rows excluded. Check the P-value cutoff, panel coverage and LD before interpreting exclusions.");
    }
}
