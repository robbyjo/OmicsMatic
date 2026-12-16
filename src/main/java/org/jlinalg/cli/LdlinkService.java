/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.net.URI;
import java.net.URLEncoder;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.time.Duration;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Original NCI API requests. Tokens are read only from the process environment. */
final class LdlinkService {
    private LdlinkService() {}

    private static final URI NIH = URI.create("https://ldlink.nih.gov/LDlinkRest/");
    private static final Gson JSON = new Gson();
    static final String HELP = """
            ldlink pair-service --pairs PAIRS.tsv --pop CEU --genome-build grch37 --out NEW
            ldlink matrix-service --variants IDS.txt --pop CEU --genome-build grch37 --measure r2|d --out NEW
            Send public variant IDs to the NIH LDlink API using LDLINK_TOKEN from the environment.
            PAIRS.tsv has 1-10 tab-separated variant pairs without a header. IDS.txt has 2-2500 distinct
            variants, one rsID or chr:position per line. Separate multiple population codes with commas.
            The service supports grch37, grch38 and grch38_high_coverage. Default timeout is 180 seconds
            (--timeout-seconds). Run one request at a time using your token. See WARNINGS.md on a skip or failure.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        return runAt(args, out, err, NIH, System.getenv("LDLINK_TOKEN"));
    }

    // Tests supply a loopback service. The public CLI always uses the fixed NIH HTTPS origin.
    static int runAt(String[] args, PrintStream out, PrintStream err, URI origin, String token) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        boolean pair = args[0].equals("pair-service");
        if (!pair && !args[0].equals("matrix-service")) {
            err.println("FAIL2. Choose ldlink pair-service or matrix-service.");
            return 2;
        }
        try {
            var allowed = new HashSet<>(Set.of("out", "genome-build", "pop", "timeout-seconds"));
            if (pair) allowed.add("pairs");
            else allowed.addAll(Set.of("variants", "measure"));
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("LDlink", args[0], options, out, err,
                    (work, manifest, warnings) -> execute(pair, options, origin, token, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. Invalid LDlink service options. See ldlink --help.");
            return 2;
        }
    }

    private static void execute(boolean pair, Map<String, String> options, URI origin, String token, Path work,
                                Map<String, Object> manifest, List<String> warnings) throws Exception {
        String build = FollowupSupport.required(options, "genome-build");
        if (!LdlinkrOriginal.BUILDS.contains(build)) throw new IOException("Select a supported --genome-build");
        String[] pops = FollowupSupport.required(options, "pop").split(",", -1);
        var seen = new HashSet<String>();
        for (String pop : pops) {
            if (!LdlinkrOriginal.POPULATIONS.contains(pop) || !seen.add(pop))
                throw new IOException("Use distinct 1000 Genomes population codes separated by commas");
        }
        String measure = options.getOrDefault("measure", "r2");
        if (!Set.of("d", "r2").contains(measure)) throw new IOException("Select r2 or d for --measure");
        int seconds = FollowupSupport.integer(options, "timeout-seconds", 180, 1, 86400);
        Path file = Path.of(FollowupSupport.required(options, pair ? "pairs" : "variants"));
        int limit = pair ? 10 : 2500;
        List<String> lines;
        try (var stream = Files.lines(file)) {
            lines = stream.limit(limit + 1L).toList();
        }
        if (lines.size() < (pair ? 1 : 2) || lines.size() > limit)
            throw new IOException(pair ? "Supply 1 to 10 pairs per request" : "Supply 2 to 2500 variants per matrix");

        var query = new JsonObject();
        query.addProperty("genome_build", build);
        query.addProperty("pop", String.join("+", pops));
        if (pair) {
            var pairs = new JsonArray();
            for (String line : lines) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 2) throw new IOException("Use two tab-separated variants per line, without a header");
                for (String variant : fields) validateVariant(variant);
                pairs.add(JSON.toJsonTree(fields));
            }
            query.add("snp_pairs", pairs);
            query.addProperty("json_out", true);
        } else {
            for (String variant : lines) validateVariant(variant);
            if (new HashSet<>(lines).size() != lines.size()) throw new IOException("Supply distinct matrix variants");
            query.addProperty("snps", String.join("\n", lines));
            query.addProperty("r2_d", measure);
        }
        String operation = pair ? "ldpair" : "ldmatrix";
        URI endpoint = origin.resolve(operation);
        manifest.put("service_endpoint", endpoint.toString());
        manifest.put("reference_build", build);
        manifest.put("populations", List.of(pops));
        manifest.put("requested_rows", lines.size());
        if (!pair) manifest.put("ld_measure", measure);
        if (token == null || token.isBlank())
            throw new VariantScoreAnalysis.Unavailable("Set LDLINK_TOKEN to your personal NIH API token, or use the local ldlink pair or matrix command");

        byte[] body = JSON.toJson(query).getBytes(StandardCharsets.UTF_8);
        Files.write(work.resolve("request.json"), body);
        String escaped = URLEncoder.encode(token, StandardCharsets.UTF_8);
        URI url = URI.create(endpoint + "?token=" + escaped);
        var client = HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NEVER)
                .connectTimeout(Duration.ofSeconds(seconds)).build();
        var request = HttpRequest.newBuilder(url).timeout(Duration.ofSeconds(seconds))
                .header("Content-Type", "application/json").POST(HttpRequest.BodyPublishers.ofByteArray(body)).build();
        Path response = work.resolve("response.tmp");
        int http;
        try {
            http = client.send(request, HttpResponse.BodyHandlers.ofFile(response, StandardOpenOption.CREATE_NEW,
                    StandardOpenOption.WRITE)).statusCode();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("The NIH reference service could not be reached. Check the network and timeout or use a local panel");
        }
        manifest.put("http_status", http);
        if (http == 401 || http == 403 || http == 429 || http == 408 || http >= 500 || (http >= 300 && http < 400))
            throw new VariantScoreAnalysis.Unavailable("NIH returned HTTP " + http + ". Check your token, service availability and quota. Retry sequentially");
        if (http < 200 || http >= 300) throw new IOException("NIH returned HTTP " + http + ". Check the query and input format");

        try (var reader = Files.newBufferedReader(response)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("NIH returned an empty response");
            if (pair || first.stripLeading().startsWith("{") || first.stripLeading().startsWith("[")) {
                if (Files.size(response) > 2_000_000) throw new IOException("Unexpectedly large LDpair or diagnostic response");
                String text = Files.readString(response);
                checkPrivate(text, token, escaped);
                JsonElement json;
                try {
                    json = JsonParser.parseString(text);
                } catch (RuntimeException invalid) {
                    throw new IOException("NIH did not return the expected JSON result");
                }
                if (json.isJsonObject() && json.getAsJsonObject().has("error")) {
                    serviceError(message(json.getAsJsonObject(), "error"));
                }
                if (!pair || !json.isJsonArray()) throw new IOException("Unexpected NIH response structure");
                validatePairs(json.getAsJsonArray(), query.getAsJsonArray("snp_pairs"), warnings);
            } else {
                validateMatrix(reader, first, lines, token, escaped, warnings);
            }
        }
        Path product = work.resolve(pair ? "pairs.json" : "matrix.tsv");
        Files.move(response, product);
        manifest.put("response_sha256", FollowupSupport.hash(product));
    }

    private static void validateVariant(String id) throws IOException {
        if (!LdlinkrOriginal.VARIANT.matcher(id).matches())
            throw new IOException("Supply a reference SNP ID or a chr:position coordinate on the selected build");
    }

    private static void checkPrivate(String value, String token, String encoded) throws IOException {
        if (value.contains(token) || value.contains(encoded))
            throw new IOException("NIH returned credential material. The response was discarded");
    }

    private static String message(JsonObject object, String key) {
        JsonElement value = object.get(key);
        if (value == null || !value.isJsonPrimitive()) return "No diagnostic text supplied";
        String clean = value.getAsString().replaceAll("[\\p{Cntrl}]+", " ").strip();
        return clean.substring(0, Math.min(clean.length(), 600));
    }

    private static void serviceError(String reason) throws Exception {
        String lower = reason.toLowerCase(Locale.ROOT);
        if (List.of("token", "quota", "concurrent", "temporarily", "registered").stream().anyMatch(lower::contains))
            throw new VariantScoreAnalysis.Unavailable("NIH declined the request. Check LDLINK_TOKEN and service availability, then retry sequentially. " + reason);
        throw new IOException("NIH could not calculate this query. " + reason);
    }

    private static void validatePairs(JsonArray rows, JsonArray queries, List<String> warnings) throws Exception {
        if (rows.size() != queries.size()) throw new IOException("NIH returned a different number of pairs than requested");
        int valid = 0;
        for (int i = 0; i < rows.size(); i++) {
            if (!rows.get(i).isJsonObject()) throw new IOException("Malformed LDpair result");
            JsonObject row = rows.get(i).getAsJsonObject();
            if (!queries.get(i).equals(row.get("pair"))) throw new IOException("Returned LDpair identifiers differ from the request");
            if (row.has("warning")) warnings.add("NIH pair " + (i + 1) + ". " + message(row, "warning"));
            if (row.has("error")) {
                warnings.add("NIH omitted pair " + (i + 1) + ". " + message(row, "error"));
                continue;
            }
            JsonObject stats = row.getAsJsonObject("statistics");
            if (stats == null || !row.has("two_by_two") || !row.has("haplotypes") || !row.has("snp1") || !row.has("snp2"))
                throw new IOException("Incomplete NIH LDpair response");
            boolean finiteR2 = ldValue(stats.get("r2"));
            boolean finiteD = ldValue(stats.get("d_prime"));
            if (!finiteD || !finiteR2) warnings.add("Pair " + (i + 1) + " has undefined LD. Check variation in the selected panel");
            valid++;
        }
        if (valid == 0) throw new VariantScoreAnalysis.Unavailable("No requested pair was available. Check the variants, build and population");
    }

    private static boolean ldValue(JsonElement value) throws IOException {
        if (value == null || !value.isJsonPrimitive()) throw new IOException("Missing LD value");
        return ldValue(value.getAsString());
    }

    private static boolean ldValue(String value) throws IOException {
        if (value.equals("NA")) return false;
        try {
            double n = Double.parseDouble(value);
            if (Double.isFinite(n) && n >= 0 && n <= 1) return true;
        } catch (NumberFormatException ignored) { }
        throw new IOException("NIH returned an invalid LD statistic");
    }

    private static void validateMatrix(BufferedReader reader, String header, List<String> variants, String token, String encoded,
                                       List<String> warnings) throws Exception {
        checkPrivate(header, token, encoded);
        String[] columns = header.split("\t", -1);
        int n = columns.length - 1;
        int requested = variants.size();
        if (!columns[0].equals("RS_number") || n == 0 || n > requested)
            throw new IOException("Unexpected NIH matrix header");
        Set<String> returned = new HashSet<>();
        for (int i = 1; i <= n; i++) {
            validateVariant(columns[i]);
            returned.add(columns[i]);
        }
        if (returned.size() != n || (variants.stream().allMatch(v -> v.startsWith("rs")) && !variants.containsAll(returned)))
            warnings.add("NIH returned duplicate or substituted marker identifiers. Check the matrix labels against the requested variants");
        boolean undefined = false;
        for (int row = 1; row <= n; row++) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Truncated NIH matrix");
            checkPrivate(line, token, encoded);
            String[] cells = line.split("\t", -1);
            if (cells.length != n + 1 || !cells[0].equals(columns[row]))
                throw new IOException("NIH matrix row labels or dimensions disagree");
            for (int i = 1; i <= n; i++) {
                if (!ldValue(cells[i])) undefined = true;
            }
        }
        for (String tail; (tail = reader.readLine()) != null;) {
            if (!tail.isBlank()) throw new IOException("Unexpected additional NIH matrix content");
        }
        if (n < requested) warnings.add("NIH returned " + n + " of " + requested + " matrix markers. Check the returned labels and build");
        if (undefined) warnings.add("The original matrix contains undefined LD cells (NA). Check variation in the selected population");
    }
}
