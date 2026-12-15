/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.net.URI;
import java.net.http.*;
import java.nio.file.*;
import java.time.Duration;
import java.util.*;

/** Streaming client for the official TOPMed v2 imputation job endpoint. */
final class TopmedSubmission {
    static final Set<String> OPTIONS = Set.of("vcf", "files", "out", "panel", "build", "population",
            "mode", "phasing", "r2-filter", "aes-encryption", "meta", "job-name", "token-env");
    static final URI ENDPOINT = URI.create("https://imputation.biodatacatalyst.nhlbi.nih.gov/api/v2/jobs/submit/imputationserver2");
    private TopmedSubmission() {}

    static int run(boolean live, Map<String,String> opts, PrintStream out, PrintStream err) throws IOException {
        return run(live, opts, out, err, ENDPOINT, "TOPMed", "TIS_TOKEN", TopmedSubmission::fields, null);
    }

    @FunctionalInterface interface Form {
        Map<String,String> fields(Map<String,String> opts) throws IOException;
    }
    @FunctionalInterface interface LiveCatalog {
        void check(String token, Map<String,String> fields, Map<String,Object> receipt) throws Exception;
    }

    static int run(boolean live, Map<String,String> opts, PrintStream out, PrintStream err, URI endpoint,
                   String provider, String tokenVariable, Form form, LiveCatalog catalog) throws IOException {
        Path dest = Path.of(FollowupSupport.required(opts, "out")).toAbsolutePath().normalize();
        Files.createDirectories(dest.getParent());
        Files.createDirectory(dest); // Reserve before sending, including concurrent invocations.
        Map<String,Object> receipt = new LinkedHashMap<>();
        receipt.put("endpoint", endpoint.toString());
        boolean attempted = false;
        try {
            Map<String,String> fields = form.fields(opts);
            receipt.put("form", fields);
            List<Path> paths = paths(opts);
            List<Map<String,Object>> files = new ArrayList<>();
            for (Path file : paths)
                files.add(Map.of("name", file.getFileName().toString(), "bytes", Files.size(file), "sha256", FollowupSupport.hash(file)));
            receipt.put("files", files);
            if (!live) {
                record(dest, receipt, "prepared", 0);
                out.println("Prepared " + paths.size() + " file(s) for review in " + dest);
                return 0;
            }
            String variable = opts.getOrDefault("token-env", tokenVariable);
            if (!variable.matches("[A-Za-z_][A-Za-z0-9_]*"))
                throw new IOException("Supply an environment variable name with --token-env");
            String token = System.getenv(variable);
            if (token == null || token.isBlank())
                throw new VariantScoreAnalysis.Unavailable("Set your own " + provider + " API token in " + variable);
            if (token.chars().anyMatch(c -> c < 33 || c > 126))
                throw new IOException("Refresh the token in your private environment");
            if (catalog != null) catalog.check(token, fields, receipt);
            String boundary = "omicsmatic-" + UUID.randomUUID();
            var request = HttpRequest.newBuilder(endpoint).timeout(Duration.ofHours(12))
                    .header("Content-Type", "multipart/form-data; boundary=" + boundary)
                    .header("X-Auth-Token", token).POST(multipart(fields, paths, boundary)).build();
            var client = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(30))
                    .followRedirects(HttpClient.Redirect.NEVER).build();
            record(dest, receipt, "submission-outcome-unknown", 2);
            attempted = true;
            var response = client.send(request, HttpResponse.BodyHandlers.ofString());
            receipt.put("http_status", response.statusCode());
            String id = acceptedId(response.statusCode(), response.body());
            receipt.put("job_id", id);
            out.println(provider+" accepted job " + id + ". Use fetch-original after it finishes.");
            record(dest, receipt, "submitted", 0);
            return 0;
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            int code = ex instanceof VariantScoreAnalysis.Unavailable ? 3 : 2;
            String state = attempted ? "submission-outcome-unknown" : code == 3 ? "skipped" : "failed";
            String reason = attempted ? "Check your "+provider+" dashboard for the recorded job name before submitting again. " +
                    (receipt.containsKey("http_status") ? "Server HTTP status " + receipt.get("http_status") + "." : "The response was interrupted or unavailable.") : ex.getMessage();
            String warning = (code == 3 ? "SKIP3. " : "FAIL2. ") + reason;
            err.println(warning);
            Files.writeString(dest.resolve("WARNINGS.md"), "# "+provider+" " + state + "\n\n" + warning + "\n");
            record(dest, receipt, state, code);
            return code;
        }
    }

    private static void record(Path dest, Map<String,Object> receipt, String state, int code) throws IOException {
        receipt.put("status", state);
        receipt.put("exit_code", code);
        Path pending = dest.resolve("analysis-status.tmp");
        Files.writeString(pending, new Gson().toJson(receipt) + "\n");
        try {
            Files.move(pending, dest.resolve("analysis-status.json"), StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
        } catch (AtomicMoveNotSupportedException ex) {
            Files.move(pending, dest.resolve("analysis-status.json"), StandardCopyOption.REPLACE_EXISTING);
        }
    }

    static Map<String,String> fields(Map<String,String> opts) throws IOException {
        Map<String,String> form = new LinkedHashMap<>();
        String panel = FollowupSupport.required(opts, "panel");
        if (!panel.equals("topmed-r3"))
            throw new VariantScoreAnalysis.Unavailable("The current API offers topmed-r3. Use historical job results for HRC or TOPMed release 2");
        form.put("refpanel", panel);
        form.put("build", choice(FollowupSupport.required(opts, "build"), "build", "hg19", "hg38"));
        form.put("population", choice(FollowupSupport.required(opts, "population"), "population", "off", "all"));
        form.put("mode", choice(opts.getOrDefault("mode", "imputation"), "mode", "imputation", "qc_only"));
        form.put("phasing", choice(opts.getOrDefault("phasing", "eagle"), "phasing", "eagle", "no_phasing"));
        double r2 = FollowupSupport.number(opts, "r2-filter", 0);
        if (r2 < 0 || r2 > 1) throw new IOException("Use --r2-filter between 0 and 1");
        form.put("r2Filter", Double.toString(r2));
        addJobSettings(form, opts);
        return form;
    }

    static void addJobSettings(Map<String,String> form, Map<String,String> opts) throws IOException {
        // Cloudgene interprets a named checkbox as checked, including when its text is "False".
        if (FollowupSupport.bool(opts, "aes-encryption", false)) form.put("aesEncryption", "True");
        if (FollowupSupport.bool(opts, "meta", false)) form.put("meta", "True");
        String name = opts.getOrDefault("job-name", "omicsmatic-" + UUID.randomUUID());
        if (name.isBlank() || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonempty job name without control characters");
        form.put("job-name", name);
    }

    private static String choice(String value, String parameter, String... allowed) throws IOException {
        if (!Arrays.asList(allowed).contains(value))
            throw new IOException("Choose --" + parameter + " from " + String.join(", ", allowed));
        return value;
    }

    private static List<Path> paths(Map<String,String> opts) throws IOException {
        if (opts.containsKey("files") == opts.containsKey("vcf")) throw new IOException("Supply either --vcf FILE or --files LIST");
        List<Path> files = new ArrayList<>();
        if (opts.containsKey("vcf")) files.add(Path.of(opts.get("vcf")));
        else {
            Path list = Path.of(opts.get("files")).toAbsolutePath();
            if (!Files.isRegularFile(list)) throw new VariantScoreAnalysis.Unavailable("Restore your VCF file list");
            for (String line : Files.readAllLines(list)) if (!line.isBlank()) files.add(list.getParent().resolve(line.strip()));
        }
        if (files.isEmpty()) throw new IOException("The VCF file list is empty");
        Set<String> names = new HashSet<>();
        for (Path file : files) {
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Restore the input VCF " + file);
            String name = file.getFileName().toString();
            if (!name.endsWith(".vcf.gz") || name.chars().anyMatch(c -> c < 32 || c >= 127 || c == '"' || c == '\\'))
                throw new IOException("Use an ASCII upload filename ending in .vcf.gz without quotes or backslashes");
            if (!names.add(name)) throw new IOException("Each uploaded VCF must have a distinct filename");
            try (var in = new BufferedInputStream(Files.newInputStream(file))) {
                if (!BlockCompressedInputStream.isValidFile(in)) throw new IOException("BGZF-compress the input with bgzip: " + name);
            }
        }
        return files;
    }

    static HttpRequest.BodyPublisher multipart(Map<String,String> fields, List<Path> files, String boundary) throws IOException {
        var parts = new ArrayList<HttpRequest.BodyPublisher>();
        for (var field : fields.entrySet()) {
            parts.add(HttpRequest.BodyPublishers.ofString("--" + boundary + "\r\nContent-Disposition: form-data; name=\""
                    + field.getKey() + "\"\r\n\r\n" + field.getValue() + "\r\n"));
        }
        for (Path file : files) {
            parts.add(HttpRequest.BodyPublishers.ofString("--" + boundary + "\r\nContent-Disposition: form-data; name=\"files\"; filename=\""
                    + file.getFileName() + "\"\r\nContent-Type: application/octet-stream\r\n\r\n"));
            parts.add(HttpRequest.BodyPublishers.ofFile(file));
            parts.add(HttpRequest.BodyPublishers.ofString("\r\n"));
        }
        parts.add(HttpRequest.BodyPublishers.ofString("--" + boundary + "--\r\n"));
        return HttpRequest.BodyPublishers.concat(parts.toArray(HttpRequest.BodyPublisher[]::new));
    }

    static String acceptedId(int status, String body) throws IOException {
        if (status < 200 || status >= 300) throw new IOException("Submission returned HTTP " + status);
        try {
            JsonObject json = JsonParser.parseString(body).getAsJsonObject();
            if (!json.getAsJsonPrimitive("success").isBoolean() || !json.get("success").getAsBoolean()
                    || !json.getAsJsonPrimitive("id").isString()) throw new IOException("Server did not confirm acceptance");
            String id = json.get("id").getAsString();
            if (!id.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")) throw new IOException("Unusable job ID");
            return id;
        } catch (RuntimeException ex) {
            throw new IOException("Malformed job response");
        }
    }
}
