/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.time.DateTimeException;
import java.time.Duration;
import java.time.Instant;
import java.time.OffsetDateTime;
import java.util.*;

/** Reconcile private RHEO run-detail snapshots. Never copy arbitrary metadata into reports. */
final class RheoReport {
    private RheoReport() {}

    private static final Set<String> EXPECTED = Set.of("automation", "package", "version", "run");
    private static final String HEADER =
            "ordinal\tstatus\tqueue_ms\truntime_ms\tdeclared\tpresent\tnulls\tabsent\tunexpected\treview\n";
    private static final String UNKNOWN = "NA\tNA\tNA\tNA\tNA";
    private static final String TIMING = "Check created_on, start_time and end_time for ordered ISO timestamps with offsets.";

    private enum Review {
        MISSING("Restore the missing run details. Do not submit again."),
        STOP("Hold failed or aborted results. Check logs and costs before retrying."),
        WAIT("Hold unfinished results. Refresh run details later without resubmitting."),
        CHECK_SCHEMA("Restore the output schema or verify outputs manually."),
        CHECK_OUTPUTS("Review absent, null or unexpected ports against the workflow contract."),
        NO_OUTPUTS("No outputs declared. Check where the automation wrote results."),
        VERIFY("Verify output values, sample identities and file integrity independently.");

        final String guidance;
        Review(String guidance) { this.guidance = guidance; }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static List<?> rows(Object source) {
        if (source instanceof List<?> list) return list;
        if (source instanceof Map<?,?>) return List.of(source);
        throw new IllegalArgumentException("Supply a JSON object or an array of objects for each file.");
    }

    private static Map<?,?> object(Object value, String field) {
        if (value instanceof Map<?,?> map) return map;
        throw new IllegalArgumentException("Check " + field + ". A JSON object is required.");
    }

    private static String id(Object value) {
        if (value instanceof String text && SevenBridgesRheo.ID.matcher(text).matches()) return text;
        throw new IllegalArgumentException("Check run, automation and package IDs for canonical lowercase UUIDs.");
    }

    private static Instant instant(Object value) {
        if (value == null) return null;
        if (value instanceof String text) return OffsetDateTime.parse(text).toInstant();
        throw new IllegalArgumentException(TIMING);
    }

    private static String millis(Instant from, Instant to) {
        if (from == null || to == null) return "NA";
        require(!to.isBefore(from), TIMING);
        return Long.toString(Duration.between(from, to).toMillis());
    }

    private static String timing(Map<?,?> run) {
        try {
            Instant created = instant(run.get("created_on"));
            Instant start = instant(run.get("start_time"));
            Instant end = instant(run.get("end_time"));
            require(created == null || end == null || !end.isBefore(created), TIMING);
            return millis(created, start) + "\t" + millis(start, end);
        } catch (DateTimeException | ArithmeticException ex) {
            // Date parser messages can include the original field.
            throw new IllegalArgumentException(TIMING);
        }
    }

    private record Outputs(String counts, Review review) {
        static Outputs inspect(Map<?,?> code, Object values) {
            Map<?,?> outputs = values == null ? Map.of() : object(values, "outputs");
            Object schema = code.get("schema");
            Object ports = schema == null ? null : object(schema, "package.schema").get("outputs");
            if (ports == null) return new Outputs(UNKNOWN, Review.CHECK_SCHEMA);
            var fields = object(ports, "package.schema.outputs");
            int present = 0, nulls = 0;
            for (Object name : fields.keySet()) {
                if (outputs.get(name) != null) present++;
                else if (outputs.containsKey(name)) nulls++;
            }
            int absent = fields.size() - present - nulls;
            int extra = outputs.size() - present - nulls;
            Review review = absent + nulls + extra != 0 ? Review.CHECK_OUTPUTS
                    : fields.isEmpty() ? Review.NO_OUTPUTS : Review.VERIFY;
            return new Outputs(fields.size() + "\t" + present + "\t" + nulls + "\t" + absent + "\t" + extra, review);
        }
    }

    private record Row(String status, String times, Outputs outputs) {
        static final Row MISSING = new Row("MISSING", "NA\tNA", new Outputs(UNKNOWN, Review.MISSING));

        static Row inspect(Map<?,?> request, Map<?,?> run) {
            var automation = object(run.get("automation"), "automation");
            var code = object(run.get("package"), "package");
            require(request.get("automation").equals(automation.get("id"))
                            && request.get("automation").equals(code.get("automation"))
                            && request.get("package").equals(code.get("id"))
                            && request.get("version").equals(code.get("version")),
                    "Identity mismatch. Recheck the automation, package, parent and exact version against --input.");
            if (!(run.get("status") instanceof String status) || !SevenBridgesRheo.STATES.contains(status))
                throw new IllegalArgumentException("Unknown run status. Check the current detailed export.");
            return new Row(status, timing(run), Outputs.inspect(code, run.get("outputs")));
        }

        Review review() {
            return switch (status) {
                case "MISSING" -> Review.MISSING;
                case "FAILED", "ABORTED" -> Review.STOP;
                case "FINISHED" -> outputs.review();
                default -> Review.WAIT;
            };
        }
    }

    static String reconcile(Object expected, Object exports, List<String> warnings) {
        var requests = new LinkedHashMap<String,Map<?,?>>();
        for (var item : rows(expected)) {
            var req = object(item, "--input");
            require(EXPECTED.equals(req.keySet()) && req.get("version") instanceof String version
                            && SevenBridgesRheo.VERSION.matcher(version).matches(),
                    "Each expected run needs only automation, package, version and run, as for rheo-status.");
            id(req.get("automation"));
            id(req.get("package"));
            require(requests.putIfAbsent(id(req.get("run")), req) == null, "Remove duplicate run IDs from --input.");
        }
        require(!requests.isEmpty(), "List at least one expected run in --input.");
        var found = new HashMap<String,Row>();
        for (var item : rows(exports)) {
            var run = object(item, "--runs");
            String key = id(run.get("id"));
            require(requests.containsKey(key), "Unexpected run. Check --runs against the expected list.");
            require(!found.containsKey(key), "Supply only one snapshot of each run in --runs.");
            found.put(key, Row.inspect(requests.get(key), run));
        }

        var statuses = new TreeMap<String,Integer>();
        var reviews = new EnumMap<Review,Integer>(Review.class);
        var table = new StringBuilder(HEADER);
        int ordinal = 0;
        for (String key : requests.keySet()) {
            Row row = found.getOrDefault(key, Row.MISSING);
            statuses.merge(row.status(), 1, Integer::sum);
            reviews.merge(row.review(), 1, Integer::sum);
            table.append(++ordinal).append('\t').append(row.status()).append('\t').append(row.times())
                    .append('\t').append(row.outputs().counts()).append('\t').append(row.review()).append('\n');
        }
        warnings.add("WARNING. Local run report only. No platform call. Remote status counts " + statuses
                + ". Check run-report.tsv in expected order. No results or charges verified.");
        reviews.forEach((review, count) -> warnings.add(review + " (" + count + "). " + review.guidance));
        return table.toString();
    }

    static void write(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Object expected = SevenBridgesValidation.readJson(opts, "input", manifest);
        Object runs = SevenBridgesValidation.readJson(opts, "runs", manifest);
        Files.writeString(dir.resolve("run-report.tsv"), reconcile(expected, runs, warnings));
    }
}
