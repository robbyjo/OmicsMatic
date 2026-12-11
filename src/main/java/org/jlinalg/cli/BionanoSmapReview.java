/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Review previously called human optical-map structural variants. */
final class BionanoSmapReview {
    private BionanoSmapReview() {}
    private static final String ANY_CONTROL = "Present_in_%_of_BNG_control_samples";
    private static final String SAME_ENZYME = ANY_CONTROL + "_with_the_same_enzyme";
    private static final Set<String> OPTIONS = Set.of("input", "out", "profile", "reference-build", "mask-bed",
            "contig-key", "mask-mode", "position-origin", "control-column", "evidence");
    private static final List<String> REQUIRED = List.of("SmapEntryID", "RefcontigID1", "RefcontigID2",
            "RefStartPos", "RefEndPos", "Confidence", "Type", "LinkID");
    private static final List<String> DERIVED = List.of("review_event_class", "score_threshold", "score_status",
            "control_percent", "control_status", "mask_status", "review_status", "manual_decision", "manual_note");
    private static final String HELP = """
            bionano smap-review --input FILE.smap[.gz] --out NEW [--profile inventory|absent-controls|p225]
                [--reference-build GRCh38|GRCh37] [--control-column all|same-enzyme]
                [--mask-bed REGIONS.bed --mask-mode breakpoints|span --position-origin zero|one]
                [--contig-key CONTIGS.tsv] [--evidence REVIEW.tsv]

            Inventory preserves every original SMAP column and call-row ID. The absent-controls profile writes
            results/selected.smap for zero healthy-control prevalence among the supplied calls (HG008 Access export).
            The P225 profile requires an explicit
            GRCh38 build, source-appropriate mask and healthy-control percentages. By default it reads the
            annotated VAP all-controls percentage when present. SVfreq and VAF are within-sample values.
            Review TSV columns: smap_sha256, SmapEntryID, and optional control_percent, event_class,
            manual_decision, manual_note. Use a header and tabs. For ambiguous same-chromosome SVs the
            evidence classes are intrachromosomal_fusion and intrachromosomal_translocation. Reviewed
            decisions are retain, reject or pending. Record a note for each retain/reject decision.
            The optional contig key has columns ref_id and bed_contig. Keep the same reference build for all files.
            Read results/calls.tsv, results/summary.tsv and WARNINGS.md. Confidence ties remain for human review.
            Missing inputs or unavailable profile evidence return SKIP3. Invalid data return FAIL2.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"}) || Arrays.equals(args, new String[]{"-h"})) {
            out.print(HELP); return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            String profile = options.getOrDefault("profile", "inventory");
            String build = options.getOrDefault("reference-build", "");
            if (!Set.of("inventory", "absent-controls", "p225").contains(profile) || !Set.of("", "GRCh38", "GRCh37").contains(build))
                throw new IllegalArgumentException("Use --profile inventory|absent-controls|p225 and --reference-build GRCh38|GRCh37.");
            if (profile.equals("p225") && !build.equals("GRCh38")) throw new IllegalArgumentException("P225 requires explicit --reference-build GRCh38.");
            if (!Set.of("all", "same-enzyme").contains(options.getOrDefault("control-column", "all")))
                throw new IllegalArgumentException("--control-column selects all or same-enzyme Bionano control percentages.");
            if (options.containsKey("mask-bed") != options.containsKey("mask-mode")
                    || options.containsKey("mask-bed") != options.containsKey("position-origin")
                    || (options.containsKey("contig-key") && !options.containsKey("mask-bed")))
                throw new IllegalArgumentException("Supply --mask-bed, --mask-mode and --position-origin together.");
            FollowupSupport.required(options, "input");
            int[] exit = {0};
            FollowupSupport.transaction(options, "bionano-smap-review", (stage, manifest) -> {
                var warnings = new ArrayList<String>();
                var results = stage.resolve("results");
                try {
                    var paths = new LinkedHashMap<String,Path>();
                    var hashes = new LinkedHashMap<String,String>();
                    for (String key : List.of("input", "mask-bed", "contig-key", "evidence")) {
                        if (options.containsKey(key)) {
                            Path p = Path.of(options.get(key)).toRealPath();
                            paths.put(key, p);
                            hashes.put(key, FollowupSupport.hash(p));
                        }
                    }
                    var notes = BionanoSmapEvidence.notes(paths.get("evidence"), hashes.get("input"));
                    var mask = paths.containsKey("mask-bed") ? new BionanoSmapEvidence.Mask(paths.get("mask-bed"), paths.get("contig-key"),
                            options.get("mask-mode"), options.get("position-origin")) : null;
                    var report = review(paths.get("input"), options, notes, mask, results);
                    for (var e : paths.entrySet()) {
                        if (!hashes.get(e.getKey()).equals(FollowupSupport.hash(e.getValue()))) throw new IOException("Input changed: --" + e.getKey());
                    }
                    manifest.put("input_sha256", hashes);
                    manifest.put("review", report);
                    if (profile.equals("absent-controls") && (int) report.get("unresolved_rows") != 0) {
                        exit[0] = 3;
                        warnings.add("SKIP3. Some independent calls lack healthy-control prevalence. Inspect calls.tsv and supply complete annotations before generating selected.smap.");
                        Files.deleteIfExists(results.resolve("selected.smap"));
                    }
                    if (profile.equals("p225")) {
                        if (mask == null || ((int) report.get("rows") > 0 && (int) report.get("rows_with_control_percent") == 0)) {
                            exit[0] = 3;
                            warnings.add("SKIP3. P225 screening lacks a reference mask or healthy-control prevalence. Consult the partial evidence in calls.tsv, then supply the missing input and rerun in a new directory.");
                        }
                        if ((int) report.get("unresolved_rows") > 0)
                            warnings.add("Unresolved calls require additional frequency, mask or event-class evidence, or adjudication of a confidence boundary. Review each reason before curation.");
                        warnings.add("P225 requires manual review after screening. QUEUE_FOR_MANUAL_REVIEW denotes candidates awaiting that step.");
                    }
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. Supply the missing file " + missing.getMessage() + " and rerun in a new output directory.");
                    if (Files.exists(results)) FollowupSupport.removeTree(results);
                } catch (IOException | RuntimeException failure) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + " Check the SMAP, reference build and evidence schema. Retry in a new directory.");
                    if (Files.exists(results)) FollowupSupport.removeTree(results);
                }
                if (!warnings.isEmpty()) {
                    Files.write(stage.resolve("WARNINGS.md"), warnings); warnings.forEach(err::println);
                }
                manifest.put("analysis_status", exit[0] == 0 ? "completed" : exit[0] == 3 ? "skipped" : "failed");
            });
            if (exit[0] == 0) out.println("Wrote " + Path.of(options.get("out"), "results"));
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " See bionano smap-review --help."); return 2;
        }
    }

    private record Score(String category, String threshold, String status) {}

    private static Score score(String rawType, double confidence, String eventClass, boolean sameContig, boolean p225) throws IOException {
        boolean intra = Set.of("translocation_intrachr", "trans_intrachr_common", "trans_intrachr_segdupe", "trans_intrachr_nbase").contains(rawType);
        if (!eventClass.isEmpty() && (!intra || !sameContig)) throw new IOException("Event-class evidence applies only to a supported same-contig translocation SMAP type.");
        String category = switch (rawType) {
            case "insertion", "deletion", "insertion_tiny", "deletion_tiny", "insertion_nbase", "deletion_nbase" -> "indel";
            case "inversion", "inversion_nbase", "inversion_repeat", "inversion_paired" -> "inversion";
            case "inversion_partial" -> "linked_inversion_detail";
            case "duplication", "duplication_split", "duplication_inverted" -> "duplication";
            default -> intra ? eventClass.isEmpty() ? "intrachromosomal_class_unresolved" : eventClass : "unmapped_type";
        };
        if (!p225) return new Score(category, "NA", "NOT_APPLIED");
        if (category.equals("linked_inversion_detail")) return new Score(category, "NA", "AUXILIARY");
        if (category.equals("duplication"))
            return new Score(category, "NA", confidence == -1 ? "UNSCORED_DUPLICATION" : "UNEXPECTED_DUPLICATION_SCORE");
        double cutoff = switch (category) {
            case "indel" -> 0;
            case "inversion" -> .7;
            case "intrachromosomal_fusion" -> .3;
            case "intrachromosomal_translocation" -> .65;
            default -> -1;
        };
        if (cutoff < 0) return new Score(category, "NA", "UNSPECIFIED");
        return new Score(category, Double.toString(cutoff), confidence < 0 ? "MISSING" : confidence < cutoff ? "BELOW"
                : confidence == cutoff ? "BOUNDARY_REVIEW" : "ABOVE");
    }

    private static String disposition(boolean p225, Score score, String prevalence, String mask) {
        if (!p225) return "INVENTORY";
        if (score.status().equals("AUXILIARY")) return "LINKED_DETAIL";
        if (prevalence.equals("AT_LEAST_1_PERCENT") || mask.equals("OVERLAP") || score.status().equals("BELOW")) return "EXCLUDE";
        return Set.of("ABOVE", "UNSCORED_DUPLICATION").contains(score.status()) && prevalence.equals("BELOW_1_PERCENT")
                && mask.equals("CLEAR") ? "QUEUE_FOR_MANUAL_REVIEW" : "UNRESOLVED";
    }

    private static double coordinate(String text) throws IOException {
        double x = Double.parseDouble(text);
        if (!Double.isFinite(x) || (x < 0 && x != -1) || x > 9_007_199_254_740_990d)
            throw new IOException("Invalid reference coordinate " + text);
        return x;
    }

    private static Map<String,Object> review(Path input, Map<String,String> options, Map<Long,BionanoSmapEvidence.Note> notes,
                                            BionanoSmapEvidence.Mask mask, Path results) throws IOException {
        String profile = options.getOrDefault("profile", "inventory");
        boolean p225 = profile.equals("p225"), absentControls = profile.equals("absent-controls");
        String controlColumn = options.getOrDefault("control-column", "all").equals("all") ? ANY_CONTROL : SAME_ENZYME;
        Map<String,Integer> counts = new TreeMap<>();
        Set<Long> ids = new HashSet<>();
        int withPercent = 0, unresolved = 0;
        boolean legacyReference = false;
        Files.createDirectory(results);
        try (var reader = FollowupSupport.textReader(input); var calls = Files.newBufferedWriter(results.resolve("calls.tsv"));
             var selected = absentControls ? Files.newBufferedWriter(results.resolve("selected.smap")) : null) {
            List<String> header = null;
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("\"#")) {
                    if (selected != null) selected.write(line + "\n");
                    if (line.isBlank()) continue;
                }
                if (line.startsWith("#h ") || line.startsWith("#h\t")) {
                    if (header != null) throw new IOException("Repeated SMAP #h header.");
                    header = List.of(line.substring(2).strip().split("\t", -1));
                    if (!header.containsAll(REQUIRED) || new HashSet<>(header).size() != header.size() || header.stream().anyMatch(DERIVED::contains))
                        throw new IOException("Invalid or ambiguous SMAP header. Required fields: " + REQUIRED);
                    if (options.containsKey("control-column") && !header.contains(controlColumn))
                        throw new IOException("Selected annotated healthy-control column is absent: " + controlColumn);
                    calls.write(String.join("\t", header) + "\t" + String.join("\t", DERIVED) + "\n");
                    continue;
                }
                if (line.startsWith("#") || line.startsWith("\"#")) {
                    String lower = line.toLowerCase(Locale.ROOT);
                    if (lower.contains("-ref ") && (lower.contains("/hg19_") || lower.contains("/grch37_"))) legacyReference = true;
                    continue;
                }
                if (header == null) throw new IOException("Expected #h SMAP header before data.");
                String[] fields = line.split("\t", -1);
                if (fields.length != header.size()) throw new IOException("Wrong SMAP column count at data row " + (ids.size() + 1));
                long id = Long.parseLong(BionanoSmapEvidence.value(header, fields, "SmapEntryID"));
                if (id <= 0 || !ids.add(id)) throw new IOException("Repeated or invalid SMAP call ID " + id);
                String type = BionanoSmapEvidence.value(header, fields, "Type");
                String chr1 = BionanoSmapEvidence.value(header, fields, "RefcontigID1");
                String chr2 = BionanoSmapEvidence.value(header, fields, "RefcontigID2");
                long link = Long.parseLong(BionanoSmapEvidence.value(header, fields, "LinkID"));
                if (link != -1 && link <= 0) throw new IOException("Invalid LinkID at row " + id);
                if (type.isBlank() || chr1.isBlank() || chr2.isBlank()) throw new IOException("Missing SMAP type or contig ID at row " + id);
                double a = coordinate(BionanoSmapEvidence.value(header, fields, "RefStartPos"));
                double b = coordinate(BionanoSmapEvidence.value(header, fields, "RefEndPos"));
                double confidence = Double.parseDouble(BionanoSmapEvidence.value(header, fields, "Confidence"));
                if (!Double.isFinite(confidence) || (confidence != -1 && (confidence < 0 || confidence > 1)))
                    throw new IOException("Invalid SMAP confidence at row " + id);
                var note = notes.getOrDefault(id, BionanoSmapEvidence.NONE);
                Double percent = BionanoSmapEvidence.percent(BionanoSmapEvidence.value(header, fields, controlColumn));
                Double attached = BionanoSmapEvidence.percent(note.percent());
                if (attached != null && percent != null && Double.compare(percent, attached) != 0)
                    throw new IOException("Conflicting control percentages for SMAP ID " + id);
                if (attached != null) percent = attached;
                if (percent != null) withPercent++;
                var score = score(type, confidence, note.eventClass(), chr1.equals(chr2) && !chr1.equals("-1"), p225);
                String prevalence = percent == null ? "MISSING" : !p225 ? "AVAILABLE" : percent < 1 ? "BELOW_1_PERCENT" : "AT_LEAST_1_PERCENT";
                String maskStatus = mask == null ? "NOT_SUPPLIED" : mask.status(chr1, a, chr2, b, type);
                String state = disposition(p225, score, prevalence, maskStatus);
                if (absentControls) {
                    state = percent == null ? score.category().equals("linked_inversion_detail") ? "LINKED_DETAIL" : "UNRESOLVED"
                            : percent == 0 ? "ABSENT_IN_CONTROLS" : "OBSERVED_IN_CONTROLS";
                    if (percent != null && percent == 0 && selected != null) selected.write(line + "\n");
                }
                if (state.equals("UNRESOLVED")) unresolved++;
                calls.write(line + "\t" + String.join("\t", score.category(), score.threshold(), score.status(),
                        percent == null ? "NA" : Double.toString(percent), prevalence, maskStatus, state,
                        note.decision().isEmpty() ? "UNRECORDED" : note.decision(), note.note()) + "\n");
                counts.merge(type + "\t" + state, 1, Integer::sum);
            }
            if (header == null) throw new IOException("Missing SMAP #h header.");
        }
        if ("GRCh38".equals(options.get("reference-build")) && legacyReference)
            throw new IOException("The actual SMAP RefAligner command identifies hg19/GRCh37, conflicting with the declared GRCh38.");
        if (mask != null && !ids.isEmpty() && !mask.sawMatchingContig
                && (mask.key == null || mask.key.values().stream().noneMatch(mask.contigs::contains)))
            throw new IOException("SMAP and BED share no observed contig names. Check the assembly and provide a matching --contig-key.");
        if (!ids.containsAll(notes.keySet())) throw new IOException("Evidence contains an ID absent from this SMAP.");
        try (var summary = Files.newBufferedWriter(results.resolve("summary.tsv"))) {
            summary.write("type\treview_status\tcall_rows\n");
            for (var e : counts.entrySet()) summary.write(e.getKey() + "\t" + e.getValue() + "\n");
        }
        return Map.of("rows", ids.size(), "rows_with_control_percent", withPercent, "unresolved_rows", unresolved,
                "profile", profile, "source_event_counts", "SMAP rows including linked details");
    }
}
