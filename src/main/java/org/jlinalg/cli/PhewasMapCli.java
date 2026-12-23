/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Ordered native implementation of PheWAS 0.99.6 mapCodesToPhecodes for diagnosis tables. */
final class PhewasMapCli {
    private PhewasMapCli() {}
    private static final Set<String> OPTIONS = Set.of("input", "map", "reference", "vocabulary", "rollup-map",
            "rollup", "distinct", "out");
    private static final Map<String,String> RELEASE_TABLES = Map.of(
            "phecode_map.tsv", "a472a37371719bb67052387395e485899601de7cd40bb0f36787f7c6dfb081f6",
            "phecode_map_icd10.tsv", "0dd5b9ec52983d5e19a9fd4cf84e0ba25d0a3a2411fec7aea8c39ca9e0392f1b",
            "phecode_rollup_map.tsv", "b685cc40e41da76ca926bc72e5c378678497ae22150c6dea29e57028a79f7a72");
    private static final String HELP = """
            phewas map-codes --input events.tsv[.gz] --reference DIR --out NEW
            phewas map-codes --input events.tsv --map vocab.tsv --rollup-map hierarchy.tsv --out NEW

            phewas associate --help    Fit binary or quantitative outcomes against scores or genotypes.
            phewas deep --help     Assign unrestricted DeepPheWAS phenotypes from prepared ICD10 records.

            Input columns must include vocabulary_id and code. Keep diagnosis codes as text.
            --vocabulary clinical (ICD9CM/ICD10CM, default) or international (ICD10)
            --rollup true|false     Expand through the hierarchy (default true).
            --distinct true|false   Keep the first copy of each complete output row (default true).
            --reference DIR        Directory of official, checksum-verified PheWAS 0.99.6 export TSVs.
            --map and --rollup-map accept custom tables. Use --rollup false for direct mapping only.
            Results are written to mapped.tsv (metadata columns, then phecode) and unmapped.tsv (missing pair counts).
            Inputs and custom reference tables may be gzip-compressed. Missing inputs return SKIP3; invalid inputs return FAIL2.
            See docs/literature/phewas-r/FOUR-STUDIES.md for the reference export and original results.
            """;
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
            .setIgnoreSurroundingSpaces(false).setTrim(false).setIgnoreEmptyLines(false).get();

    private record Diagnosis(String vocabulary, String code) {}
    private record Counts(long input, long output, long unmapped, long unrolled, long emptyDirect) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        if (args[0].equals("associate")) return PhewasAssociationCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args[0].equals("deep")) return DeepPhewasCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (!args[0].equals("map-codes")) {
            err.println("FAIL2. Use phewas map-codes, phewas deep, phewas associate or phewas --help.");
            return 2;
        }
        if (args.length == 2 && args[1].equals("--help")) { out.print(HELP); return 0; }
        try {
            Map<String,String> opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            String destination = FollowupSupport.required(opt, "out");
            int[] exit = {0};
            // Check readability before hashing each input so unavailable inputs retain SKIP3 diagnostics.
            FollowupSupport.transaction(Map.of("out", destination), "phewas-map-codes", (directory, manifest) -> {
                manifest.put("options", opt);
                List<String> warnings = new ArrayList<>();
                Path results = directory.resolve("results");
                try {
                    boolean roll = FollowupSupport.bool(opt, "rollup", true);
                    boolean distinct = FollowupSupport.bool(opt, "distinct", true);
                    String vocabulary = opt.getOrDefault("vocabulary", "clinical");
                    if (!Set.of("clinical", "international").contains(vocabulary))
                        throw new IllegalArgumentException("Choose --vocabulary clinical or international.");
                    if (opt.containsKey("map") && opt.containsKey("vocabulary"))
                        throw new IllegalArgumentException("Use --vocabulary for a released reference or --map for a supplied table.");
                    if (!roll && opt.containsKey("rollup-map"))
                        throw new IllegalArgumentException("Remove --rollup-map or enable --rollup.");
                    Path input = Path.of(FollowupSupport.required(opt, "input")).toAbsolutePath().normalize();
                    String mapName = vocabulary.equals("clinical") ? "phecode_map.tsv" : "phecode_map_icd10.tsv";
                    Path map = supplied(opt, "map", mapName);
                    Path rollup = roll ? supplied(opt, "rollup-map", "phecode_rollup_map.tsv") : null;
                    var fingerprints = new LinkedHashMap<Path,String>();
                    for (Path f : roll ? List.of(input, map, rollup) : List.of(input, map)) {
                        if (!Files.isRegularFile(f) || !Files.isReadable(f))
                            throw new Missing("Restore the readable file " + f + ". See docs/literature/phewas-r/FOUR-STUDIES.md.");
                        fingerprints.put(f, FollowupSupport.hash(f));
                    }
                    var hashes = new LinkedHashMap<String,String>();
                    fingerprints.forEach((file,hash) -> hashes.put(file.toString(),hash));
                    manifest.put("input_sha256", hashes);
                    manifest.put("vocabulary_map", opt.containsKey("map") ? "custom" : vocabulary);
                    manifest.put("rollup", roll);
                    manifest.put("distinct", distinct);
                    if (!opt.containsKey("map")) verifyReleaseTable(map, mapName, fingerprints.get(map));
                    if (roll && !opt.containsKey("rollup-map"))
                        verifyReleaseTable(rollup, "phecode_rollup_map.tsv", fingerprints.get(rollup));
                    Files.createDirectory(results);
                    Counts n = translate(input, map, rollup, distinct, results);
                    RegenieRuntime.verify(fingerprints);
                    if (n.unmapped > 0) warnings.add(n.unmapped + " input rows had no vocabulary/code match. See results/unmapped.tsv and verify the input vocabulary.");
                    if (n.emptyDirect > 0) warnings.add(n.emptyDirect + " direct mappings had a literal empty phecode in the reference. "
                            + "Treat an empty value as unspecified. Use --rollup false to inspect the direct mappings.");
                    if (n.unrolled > 0) warnings.add(n.unrolled + " direct mappings had no hierarchy entry. "
                            + "Use --rollup false to inspect them and check the hierarchy version.");
                    if (n.output == 0) warnings.add("The mapping produced no rows. Check the vocabulary labels, literal diagnosis-code strings and reference selection.");
                    manifest.put("input_rows", n.input);
                    manifest.put("output_rows", n.output);
                    manifest.put("unmapped_input_rows", n.unmapped);
                    manifest.put("unmatched_rollup_mappings", n.unrolled);
                    manifest.put("empty_direct_phecodes", n.emptyDirect);
                    manifest.put("phewas_reference_implementation", "0.99.6 mapCodesToPhecodes");
                    manifest.put("analysis_status", warnings.isEmpty() ? "completed" : "completed-with-warnings");
                } catch (Missing e) {
                    exit[0] = 3;
                    warnings.add("SKIP3. " + e.getMessage());
                    manifest.put("analysis_status", "skipped");
                } catch (IOException | IllegalArgumentException | IllegalStateException | UncheckedIOException e) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage() + " Correct the inputs and retry in a new output directory.");
                    manifest.put("analysis_status", "failed");
                }
                if (exit[0] != 0 && Files.exists(results)) PredictDbTraining.remove(results);
                if (!warnings.isEmpty()) {
                    Files.write(directory.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
            });
            if (exit[0] == 0) out.println("Wrote PheWAS code mappings to " + Path.of(destination, "results"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + " See phewas --help.");
            return 2;
        }
    }

    private static void verifyReleaseTable(Path path, String name, String fileHash) throws IOException {
        String contentHash = fileHash;
        if (path.getFileName().toString().endsWith(".gz")) {
            try {
                MessageDigest sha = MessageDigest.getInstance("SHA-256");
                try (var raw = Files.newInputStream(path); var decoded = new GZIPInputStream(raw);
                     var digest = new DigestInputStream(decoded, sha)) {
                    digest.transferTo(OutputStream.nullOutputStream());
                }
                contentHash = HexFormat.of().formatHex(sha.digest());
            } catch (NoSuchAlgorithmException impossible) {
                throw new AssertionError(impossible);
            }
        }
        if (!RELEASE_TABLES.get(name).equals(contentHash))
            throw new IOException("PheWAS 0.99.6 reference checksum mismatch for " + name
                    + ". Restore the official UTF-8 TSV export or supply an intentional custom table with "
                    + (name.equals("phecode_rollup_map.tsv") ? "--rollup-map" : "--map") + ".");
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    private static Path supplied(Map<String,String> opt, String key, String file) throws Missing {
        if (opt.containsKey(key)) return Path.of(FollowupSupport.required(opt, key)).toAbsolutePath().normalize();
        if (opt.containsKey("reference")) {
            Path root = Path.of(FollowupSupport.required(opt, "reference")).toAbsolutePath().normalize();
            Path plain = root.resolve(file);
            Path gzip = root.resolve(file + ".gz");
            return Files.exists(plain) || !Files.exists(gzip) ? plain : gzip;
        }
        throw new Missing("Supply --reference DIR or --" + key + " FILE. See docs/literature/phewas-r/FOUR-STUDIES.md.");
    }

    private static List<String> columns(CSVParser table, String... required) throws IOException {
        List<String> names = table.getHeaderNames();
        if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size() ||
                !names.containsAll(List.of(required)))
            throw new IOException("Expected unique nonblank column names including " + String.join(", ", required) + ".");
        return names;
    }

    private static int referenceWidth(CSVParser table, String... required) throws IOException {
        int size = columns(table, required).size();
        if (size != required.length)
            throw new IOException("Reference tables must contain exactly " + String.join(", ", required) + ".");
        return size;
    }

    private static void checkWidth(CSVRecord row, int width) throws IOException {
        if (row.size() != width) throw new IOException("Unexpected field count at record " + row.getRecordNumber());
    }

    private static String key(CSVRecord row, String field) throws IOException {
        String value = row.get(field);
        if (value.isEmpty()) throw new IOException("Empty " + field + " at reference record " + row.getRecordNumber());
        return value;
    }

    private static void writeRow(BufferedWriter writer, String... fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i != 0) writer.write('\t');
            String value = fields[i];
            boolean quoted = (value.isEmpty() && fields.length == 1) || value.indexOf('\t') >= 0
                    || value.indexOf('\r') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('"') >= 0;
            if (quoted) {
                writer.write('"');
                writer.write(value.replace("\"", "\"\""));
                writer.write('"');
            } else writer.write(value);
        }
        writer.write('\n');
    }

    private static Counts translate(Path input, Path mapping, Path hierarchy, boolean distinct, Path results) throws IOException {
        Map<Diagnosis,List<String>> codes = new HashMap<>();
        try (BufferedReader reader = FollowupSupport.textReader(mapping); CSVParser table = TSV.parse(reader)) {
            int width = referenceWidth(table,"vocabulary_id","code","phecode");
            for (CSVRecord row : table) {
                checkWidth(row,width);
                Diagnosis label = new Diagnosis(key(row,"vocabulary_id"),key(row,"code"));
                // The released international map contains 139 literal empty phecodes.
                codes.computeIfAbsent(label, ignored -> new ArrayList<>()).add(row.get("phecode"));
            }
        }
        Map<String,List<String>> parents = new HashMap<>();
        if (hierarchy != null) {
            try (BufferedReader reader = FollowupSupport.textReader(hierarchy); CSVParser table = TSV.parse(reader)) {
                int width = referenceWidth(table,"code","phecode_unrolled");
                for (CSVRecord row : table) {
                    checkWidth(row,width);
                    parents.computeIfAbsent(key(row,"code"), ignored -> new ArrayList<>()).add(key(row,"phecode_unrolled"));
                }
            }
        }
        Set<List<String>> seenDirect = distinct ? new HashSet<>() : null;
        Set<List<String>> seenOutput = distinct && hierarchy!=null ? new HashSet<>() : null;
        Map<Diagnosis,Long> missing = new LinkedHashMap<>();
        long inputRows = 0, outputRows = 0, unmapped = 0, unrolled = 0, emptyDirect = 0;
        try (BufferedReader reader = FollowupSupport.textReader(input); CSVParser events = TSV.parse(reader);
             BufferedWriter writer = Files.newBufferedWriter(results.resolve("mapped.tsv"))) {
            List<String> header = columns(events,"vocabulary_id","code");
            if (header.contains("phecode") || hierarchy != null && header.contains("phecode_unrolled"))
                throw new IOException("Input metadata collides with the PheWAS output column names.");
            List<String> metadata = header.stream().filter(n -> !n.equals("vocabulary_id") && !n.equals("code")).toList();
            String[] fields = Arrays.copyOf(metadata.toArray(String[]::new), metadata.size()+1);
            fields[metadata.size()] = "phecode";
            writeRow(writer, fields);
            for (CSVRecord event : events) {
                checkWidth(event,header.size());
                inputRows++;
                Diagnosis diagnosis = new Diagnosis(event.get("vocabulary_id"),event.get("code"));
                List<String> direct = codes.get(diagnosis);
                if (direct == null) {
                    unmapped++;
                    missing.merge(diagnosis,1L,Long::sum);
                    continue;
                }
                for (int i=0; i<metadata.size(); i++) fields[i]=event.get(metadata.get(i));
                for (String phecode : direct) {
                    fields[metadata.size()]=phecode;
                    if (seenDirect != null && !seenDirect.add(List.of(fields.clone()))) continue;
                    if (phecode.isEmpty()) emptyDirect++;
                    if (hierarchy == null) {
                        writeRow(writer, fields);
                        outputRows++;
                    } else {
                        List<String> expanded=parents.get(phecode);
                        if (expanded == null) { unrolled++; continue; }
                        for (String parent : expanded) {
                            fields[metadata.size()] = parent;
                            if (seenOutput==null || seenOutput.add(List.of(fields.clone()))) {
                                writeRow(writer, fields);
                                outputRows++;
                            }
                        }
                    }
                }
            }
        }
        try (BufferedWriter audit = Files.newBufferedWriter(results.resolve("unmapped.tsv"))) {
            writeRow(audit, "vocabulary_id", "code", "input_rows");
            for (var item : missing.entrySet()) {
                Diagnosis diagnosis=item.getKey();
                writeRow(audit, diagnosis.vocabulary, diagnosis.code, item.getValue().toString());
            }
        }
        return new Counts(inputRows,outputRows,unmapped,unrolled,emptyDirect);
    }
}
