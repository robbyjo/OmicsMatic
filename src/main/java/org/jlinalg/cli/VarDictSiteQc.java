/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.omics.CellexStatistics;

/** Eligibility, MSI and mismatch site masks from P036's published cohort-level mutation QC. */
final class VarDictSiteQc {
    private VarDictSiteQc() {}

    private static final String HELP = """
            vardict p036-site-qc --table PRE_QC.tsv[.gz] --out NEW
              [--high-msi 5] [--mean-nm 4] [--min-cov 10000]
            Supply the complete combined, pre-QC P036-style table with CHROM, POS, ID, TYPE,
            NM, FRACTION_N, CLASS_COVERAGE, DEPTH, MSI, SAMPLE, PATIENT, MUT_ID, VAF,
            REF_COUNTS and VAR_COUNTS. Run the original VCF annotation first.
            Results report initial eligibility, eligibility after the somatic and read-depth
            filters, and the two coordinate-wide masks on every row. Other study masks and
            the relaxed signature analysis require separate operations.
            Missing inputs skip (3). Malformed data fail (2). Check WARNINGS.md.
            """;
    private static final List<String> COLUMNS = List.of(
            "CHROM", "POS", "ID", "TYPE", "NM", "FRACTION_N", "CLASS_COVERAGE", "DEPTH", "MSI",
            "SAMPLE", "PATIENT", "MUT_ID", "VAF", "REF_COUNTS", "VAR_COUNTS");
    private static final Set<String> POSITIVE_INFINITY = Set.of("inf", "+inf", "infinity", "+infinity");
    private static final Set<String> MISSING = Set.of("", "#N/A", "#N/A N/A", "#NA", "-1.#IND",
            "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL",
            "NaN", "n/a", "nan", "null");
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setTrim(false).setRecordSeparator("\n").get();
    private static final CSVFormat INPUT = TSV.builder().setHeader().setSkipHeaderRecord(true).get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("table", "out", "high-msi", "mean-nm", "min-cov"));
            Path target = Path.of(FollowupSupport.required(options, "out"));
            int[] exit = {0};
            FollowupSupport.transaction(Map.of("out", target.toString()), "vardict-p036-site-qc", (dir, manifest) -> {
                manifest.put("options", options);
                Path table = Path.of(FollowupSupport.required(options, "table")).toAbsolutePath().normalize();
                if (!Files.isRegularFile(table) || !Files.isReadable(table)) {
                    exit[0] = 3;
                    warn(dir, manifest, err, "skipped", "SKIP3. Supply a readable combined pre-QC --table.");
                    return;
                }
                Path work = Files.createTempDirectory(dir, ".site-qc-");
                try {
                    double msiCut = FollowupSupport.number(options, "high-msi", 5);
                    double nmCut = FollowupSupport.number(options, "mean-nm", 4);
                    double minCov = FollowupSupport.number(options, "min-cov", 10000);
                    Path copy = work.resolve(table.getFileName().toString().endsWith(".gz") ? "input.tsv.gz" : "input.tsv");
                    Files.copy(table, copy);
                    String sha = FollowupSupport.hash(copy);
                    Path results = Files.createDirectory(work.resolve("results"));
                    Map<String, Object> summary = evaluate(copy, results, msiCut, nmCut, minCov);
                    summary.put("pre_qc_table_sha256", sha);
                    summary.put("source_commit", "e7bbb9e48c41ddec2a87db557f1d937bfd6d5042");
                    Files.writeString(results.resolve("run.json"), RegenieRuntime.json(summary) + "\n");
                    if (!sha.equals(FollowupSupport.hash(table))) {
                        throw new IOException("Input changed during QC. Retry with a stable copy.");
                    }
                    Files.move(results, dir.resolve("results"));
                    manifest.put("input_sha256", Map.of(table.toString(), sha));
                    manifest.put("analysis_status", "completed");
                } catch (IOException | IllegalArgumentException | java.io.UncheckedIOException error) {
                    exit[0] = 2;
                    warn(dir, manifest, err, "failed", "FAIL2. " + error.getMessage()
                            + " Check the pre-QC columns and retry with a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (exit[0] == 0) out.println("Wrote P036 site masks and row decisions to " + target.resolve("results"));
            return exit[0];
        } catch (Exception error) {
            err.println("FAIL2. " + error.getMessage() + " See vardict p036-site-qc --help.");
            return 2;
        }
    }

    private static void warn(Path dir, Map<String, Object> manifest, PrintStream err, String status,
                             String message) throws IOException {
        manifest.put("analysis_status", status);
        Files.writeString(dir.resolve("WARNINGS.md"), message + "\n");
        err.println(message);
    }

    private record Site(String chromosome, long position) {}
    private record Row(long number, Site site, String id, String type, double nm, double msi, boolean eligible,
                       String sample, String patient, String mutationId, double vaf, double coverage) {}
    @FunctionalInterface private interface Visit { void accept(Row row) throws IOException; }

    private static double number(CSVRecord row, String key) {
        String text = row.get(key);
        if (MISSING.contains(text)) return Double.NaN;
        String numeric = text.strip();
        String canonical = numeric.toLowerCase(java.util.Locale.ROOT);
        if (POSITIVE_INFINITY.contains(canonical)) return Double.POSITIVE_INFINITY;
        if (canonical.equals("-inf") || canonical.equals("-infinity")) return Double.NEGATIVE_INFINITY;
        try {
            double value = Double.parseDouble(numeric);
            if (!Double.isFinite(value) || canonical.indexOf('x') >= 0 || canonical.endsWith("f") || canonical.endsWith("d")) {
                throw new NumberFormatException();
            }
            return value;
        } catch (NumberFormatException invalid) {
            throw new IllegalArgumentException("Invalid " + key + " at record " + row.getRecordNumber() + ".");
        }
    }

    private static long scan(Path file, Visit visit) throws IOException {
        long count = 0;
        try (var source = FollowupSupport.textReader(file); var parser = INPUT.parse(source)) {
            for (String name : COLUMNS) {
                if (java.util.Collections.frequency(parser.getHeaderNames(), name) != 1) {
                    throw new IOException("Expected exactly one " + name + " column.");
                }
            }
            for (CSVRecord fields : parser) {
                ++count;
                if (!fields.isConsistent()) throw new IOException("Ragged record " + count + ".");
                String chromosome = fields.get("CHROM");
                long position;
                try {
                    position = Long.parseLong(fields.get("POS"));
                } catch (NumberFormatException bad) {
                    throw new IOException("Invalid POS at record " + count + ".");
                }
                if (position < 1 || chromosome.isBlank() || MISSING.contains(chromosome)) {
                    throw new IOException("Missing chromosome or invalid coordinate at record " + count + ".");
                }
                String type = fields.get("TYPE");
                double nm = number(fields, "NM");
                double fraction = number(fields, "FRACTION_N");
                boolean eligible = !fields.get("CLASS_COVERAGE").equals("LOW")
                        && !Double.isNaN(number(fields, "DEPTH"))
                        && ((nm <= 5 && fraction < .05) || (!type.equals("SNV") && fraction < .1));
                visit.accept(new Row(count, new Site(chromosome, position), fields.get("ID"), type,
                        nm, number(fields, "MSI"), eligible, key(fields.get("SAMPLE")), key(fields.get("PATIENT")),
                        key(fields.get("MUT_ID")), number(fields, "VAF"),
                        number(fields, "REF_COUNTS") + number(fields, "VAR_COUNTS")));
            }
        }
        return count;
    }

    private static String key(String value) {
        return MISSING.contains(value) ? null : value;
    }

    /** The 14 sample exclusions in the released filter_somatic_function_nicky, pinned by literal UTF-8 ID. */
    private static final Set<String> EXCLUDED_SAMPLE_SHA256 = Set.of(
            "5b7287a3b94d3cafc51ce7d263e34e347adbc75baaeb413e973d5a0f3ba97f70",
            "3d8707691ec8e5903e7e79065f680c5f8dddd5b6c3917490acd5fc546dc0bfad",
            "59ed58fdb211b8801ad5b98ed6afb55465ebc3ce4c6e6446438f7a70173ce49a",
            "f309560303d7a0564f3b37537d768f004f6858ef12ffa28d3355fcd7625dec80",
            "0db22b4812f8f426979fa461789e06d2c01d6d42d223066f20f2de07f8c991d4",
            "2e8850ef6e88a401d8d7a3659dad2f2b68be78f1caa69587489f40e2b39c04d9",
            "c04850a324cf4d65dc5fc917ccdb3c38b4c0a4987527edf4f7a4b421e6318b71",
            "5977bf40f6bad2596af3a2711ed748b38451c20d7d2c2903408195e85203f827",
            "a6e2d77fc8139f298e89ca534357542ef82475585425fd5c4949d571be88d776",
            "12a005287621ac8c3fd3b1e9cc863445b1f0f7fb71c1fe506d5cad3d3cc983ff",
            "be862d183c6cc2aadb0486b7c50ad1398b9143a6454fd264bcee6e4fb236b15a",
            "8226cb5ba77df82911888b571efc17ceff258c48c61692f438e08ac6c295d27a",
            "a7c7cb77bc0687ea681162a24dd8badc583ca9468407543c6d95cb4ae2a64d25",
            "5a92d9514d286e57f9b9da5bbf5ff4f7b11541a450291c6a366285fbe34514c3");

    private static boolean studyExcluded(String sample) {
        try {
            byte[] sha = MessageDigest.getInstance("SHA-256").digest(sample.getBytes(StandardCharsets.UTF_8));
            return EXCLUDED_SAMPLE_SHA256.contains(HexFormat.of().formatHex(sha));
        } catch (NoSuchAlgorithmException impossible) {
            throw new AssertionError(impossible);
        }
    }

    /** Model set membership on the initially eligible population, before the minimum coverage filter. */
    private static final class SomaticCohort {
        private record PatientMutation(String patient, String id) {}
        private final Map<String, Boolean> excludedSamples = new HashMap<>();
        private final Map<String, Set<String>> normalSamplesByPatient = new LinkedHashMap<>();
        private final Map<String, Set<String>> homozygousBySample = new HashMap<>();
        private final Map<String, Set<PatientMutation>> heterozygousBySample = new HashMap<>();
        private final Map<String, Set<String>> germlineByPatient = new HashMap<>();
        private final Set<String> highVafMutationIds = new HashSet<>();

        void observe(Row row) throws IOException {
            if (!row.eligible) return;
            if (row.sample == null && row.patient != null) {
                throw new IOException("Missing SAMPLE for an eligible row with a known PATIENT at record "
                        + row.number + ". Supply the sample name used in the author's normal-sample rule.");
            }
            boolean excluded = row.sample != null && excludedSamples.computeIfAbsent(row.sample, VarDictSiteQc::studyExcluded);
            if (!excluded && row.vaf > 0.15) highVafMutationIds.add(row.mutationId);
            // The release iterates patients in occurrence order, even if their first row is metastatic.
            if (row.patient != null) normalSamplesByPatient.computeIfAbsent(row.patient, ignored -> new HashSet<>());
            if (row.sample == null || row.sample.contains("_M_") || row.sample.contains("_DNA_TH_")) return;
            if (row.patient != null) {
                normalSamplesByPatient.get(row.patient).add(row.sample);
            }
            if (row.vaf > 0.95) {
                homozygousBySample.computeIfAbsent(row.sample, ignored -> new HashSet<>()).add(row.mutationId);
            } else if (row.vaf > 0.15 && row.vaf < 0.85) {
                heterozygousBySample.computeIfAbsent(row.sample, ignored -> new HashSet<>())
                        .add(new PatientMutation(row.patient, row.mutationId));
            }
        }

        void finish() {
            Map<String, Set<String>> previouslyHom = new HashMap<>();
            normalSamplesByPatient.forEach((patient, samples) -> {
                Set<String> hom = new HashSet<>();
                for (String sample : samples) {
                    if (homozygousBySample.containsKey(sample)) hom.addAll(homozygousBySample.get(sample));
                }
                // The original selects candidate rows by sample name. A shared sample name can carry
                // rows from another patient, so retain HOM assignments already made in earlier iterations.
                Set<String> het = new HashSet<>();
                for (String sample : samples) {
                    var candidates = heterozygousBySample.get(sample);
                    if (candidates == null) continue;
                    for (var candidate : candidates) {
                        Set<String> homForRow = patient.equals(candidate.patient) ? hom : previouslyHom.get(candidate.patient);
                        if (homForRow == null || !homForRow.contains(candidate.id)) het.add(candidate.id);
                    }
                }
                if (!hom.isEmpty() || !het.isEmpty()) {
                    Set<String> excluded = new HashSet<>(hom);
                    excluded.addAll(het);
                    germlineByPatient.put(patient, excluded);
                    hom.removeAll(het);
                    previouslyHom.put(patient, hom);
                }
            });
            normalSamplesByPatient.clear();
            homozygousBySample.clear();
            heterozygousBySample.clear();
        }

        boolean eligible(Row row, double minCov) {
            Set<String> germline = germlineByPatient.get(row.patient);
            return row.eligible && !Boolean.TRUE.equals(excludedSamples.get(row.sample))
                    && !highVafMutationIds.contains(row.mutationId)
                    && (germline == null || !germline.contains(row.mutationId))
                    && row.vaf <= 0.01 && row.coverage > minCov;
        }
    }

    /** pandas Series.mean drops missing values from the count while preserving their reduction positions. */
    private static final class Mismatches {
        private double first;
        private double[] values;
        private int count;
        private int observed;
        private double mean = Double.NaN;

        void add(double value) {
            if (Double.isNaN(value)) value = 0;
            else observed++;
            if (count == 0) first = value;
            else {
                if (count == 1) {
                    values = new double[4];
                    values[0] = first;
                } else if (count == values.length) {
                    values = Arrays.copyOf(values, Math.multiplyExact(count, 2));
                }
                values[count] = value;
            }
            count++;
        }
        void finish() {
            if (observed > 0) {
                mean = count == 1 ? first : CellexStatistics.numpySum(Arrays.copyOf(values, count), false) / observed;
            }
            values = null;
        }
    }

    private static void writeRow(BufferedWriter writer, Object... fields) throws IOException {
        writer.write(TSV.format(fields));
        writer.write('\n');
    }

    private static Map<String, Object> evaluate(Path input, Path results, double msiCut, double nmCut, double minCov)
            throws IOException {
        var means = new HashMap<String, Mismatches>();
        var masks = new LinkedHashMap<Site, Integer>();
        long[] eligible = {0};
        long[] preMask = {0};
        var cohort = new SomaticCohort();
        long count = scan(input, row -> {
            cohort.observe(row);
            if (row.eligible) eligible[0]++;
        });
        cohort.finish();
        scan(input, row -> {
            if (!cohort.eligible(row, minCov)) return;
            preMask[0]++;
            if (!MISSING.contains(row.id)) means.computeIfAbsent(row.id, key -> new Mismatches()).add(row.nm);
            if (row.type.equals("INDEL") && row.msi > msiCut) masks.put(row.site, 1);
        });
        means.values().forEach(Mismatches::finish);
        scan(input, row -> {
            var group = means.get(row.id);
            if (cohort.eligible(row, minCov) && group != null && group.mean > nmCut) {
                masks.merge(row.site, 2, (existing, mismatch) -> existing | mismatch);
            }
        });

        try (BufferedWriter sites = Files.newBufferedWriter(results.resolve("sites.tsv"))) {
            writeRow(sites, "CHROM", "POS", "high_msi", "high_mean_nm");
            for (var entry : masks.entrySet()) {
                writeRow(sites, entry.getKey().chromosome, entry.getKey().position,
                        (entry.getValue() & 1) != 0, (entry.getValue() & 2) != 0);
            }
        }
        long[] retained = {0};
        try (BufferedWriter rows = Files.newBufferedWriter(results.resolve("rows.tsv"))) {
            writeRow(rows, "input_row", "CHROM", "POS", "ID", "initially_eligible", "pre_mask_eligible", "mean_nm",
                    "high_msi_site", "high_mean_nm_site", "passes_selected_rules");
            scan(input, row -> {
                int mask = masks.getOrDefault(row.site, 0);
                var group = means.get(row.id);
                boolean pre = cohort.eligible(row, minCov);
                double mean = pre && group != null ? group.mean : Double.NaN;
                boolean pass = pre && mask == 0;
                if (pass) retained[0]++;
                writeRow(rows, row.number, row.site.chromosome, row.site.position, row.id, row.eligible, pre,
                        Double.isNaN(mean) ? "" : Double.toString(mean), (mask & 1) != 0, (mask & 2) != 0, pass);
            });
        }
        var summary = new LinkedHashMap<String, Object>();
        summary.put("input_rows", count);
        summary.put("initially_eligible_rows", eligible[0]);
        summary.put("pre_mask_eligible_rows", preMask[0]);
        summary.put("min_cov_exclusive", minCov);
        summary.put("masked_coordinates", masks.size());
        summary.put("rows_passing_selected_rules", retained[0]);
        summary.put("high_msi_cutoff_exclusive", msiCut);
        summary.put("mean_nm_cutoff_exclusive", nmCut);
        return summary;
    }
}
