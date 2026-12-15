/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.InputStream;
import java.net.HttpURLConnection;
import java.net.URI;
import java.net.URISyntaxException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Downloads one named result from a completed TOPMed Imputation Server v2 job. */
final class TopmedOriginal {
    static final Set<String> OPTIONS = Set.of("out", "job-id", "file", "metadata", "result-file", "token-env", "sha256");
    private static final URI SERVER = URI.create("https://imputation.biodatacatalyst.nhlbi.nih.gov");
    private static final int MAX_METADATA = 16 * 1024 * 1024;
    private static final Pattern BYTES = Pattern.compile("(\\d+)\\s*(?:bytes?|B)?", Pattern.CASE_INSENSITIVE);
    private TopmedOriginal() {}

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        run(opts, out, manifest, warnings, SERVER, "TOPMed");
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings,
                    URI server, String provider) throws Exception {
        String variable = opts.get("token-env");
        if (variable != null && !variable.matches("[A-Za-z_][A-Za-z0-9_]*")) {
            throw new IOException("Pass an environment variable name with --token-env. Keep its value out of the command.");
        }
        boolean saved = opts.containsKey("metadata") || opts.containsKey("result-file");
        if (saved && (variable != null || !opts.containsKey("metadata") || !opts.containsKey("result-file"))) {
            throw new IOException("Use both --metadata and --result-file for a saved response, or --token-env for the "+provider+" service.");
        }
        fetch(opts, out, manifest, warnings, server, saved || variable == null ? null : System.getenv(variable), provider);
    }

    // Only the package test supplies a loopback origin. The command always uses SERVER.
    static void fetch(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings,
                      URI origin, String token) throws Exception {
        fetch(opts, out, manifest, warnings, origin, token, "TOPMed");
    }

    static void fetch(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings,
                      URI origin, String token, String provider) throws Exception {
        String job = FollowupSupport.required(opts, "job-id");
        if (!job.matches("job-[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*")) throw new IOException("Provide the job ID from the "+provider+" results page.");
        String name = FollowupSupport.required(opts, "file");
        validateName(name);
        String expected = opts.get("sha256");
        if (expected != null && !expected.matches("(?i)[a-f0-9]{64}")) throw new IOException("Provide a 64-digit SHA-256 of the file bytes.");
        boolean offline = opts.containsKey("metadata");
        if (!offline && (token == null || token.isBlank())) throw new VariantScoreAnalysis.Unavailable(
                "Set the explicitly named --token-env variable to an authorized "+provider+" API token, or use --metadata with --result-file.");
        if (!offline && !token.chars().allMatch(c -> c > 32 && c < 127)) throw new IOException("Set the credential variable to the token alone without whitespace.");
        byte[] metadata;
        if (offline) {
            try (var input = Files.newInputStream(readable(opts.get("metadata")))) { metadata = bounded(input); }
        } else {
            try (var reply = get(origin, "/api/v2/jobs/" + job, token, true, provider)) { metadata = bounded(reply.body()); }
        }
        Entry entry = select(metadata, job, name, provider, opts.get("expected-application"));
        Path local = offline ? readable(opts.get("result-file")) : null;
        if (offline && !local.getFileName().toString().equals(name.substring(name.lastIndexOf('/') + 1)) && expected == null)
            throw new IOException("The supplied result basename differs from the selected file. Supply its independently verified --sha256 or restore the original name.");
        // Output directory is the shared transaction's new private stage.
        Path result = out.resolve("files").resolve(name);
        Files.createDirectories(result.getParent());
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        Path partial = Files.createTempFile(result.getParent(), ".download-", ".part");
        long count;
        try {
            if (offline) {
                try (var input = Files.newInputStream(local)) { count = copy(input, partial, digest); }
            } else {
                try (var reply = get(origin, "/share/results/" + entry.key() + "/" + name, token, false, provider)) {
                    if (reply.html() && !name.toLowerCase(java.util.Locale.ROOT).matches(".*\\.html?"))
                        throw new IOException(provider+" returned an HTML page for a selected data file. Check job access in the browser.");
                    count = copy(reply.body(), partial, digest);
                    if (reply.length() >= 0 && count != reply.length()) throw new IOException("The response length changed during download. Retry the selected file.");
                }
            }
            if (entry.bytes() >= 0 && count != entry.bytes()) throw new IOException("Result length disagrees with the exact byte count in job metadata. Restore the matching result and retry.");
            String actual = HexFormat.of().formatHex(digest.digest());
            if (expected != null && !expected.equalsIgnoreCase(actual)) throw new IOException("Result SHA-256 differs from --sha256. Verify the file selection and restore the correct bytes.");
            Files.move(partial, result);
            if (expected == null) warnings.add("A SHA-256 was calculated locally. Provide --sha256 to compare with an independently known file checksum.");
            manifest.put("protocol", provider+" Imputation Server v2");
            if (entry.application()!=null) manifest.put("upstream_application",entry.application());
            manifest.put("retrieval", offline ? "supplied metadata and result" : "authenticated service GET");
            manifest.put("job_state", entry.state());
            manifest.put("result", "files/" + name);
            manifest.put("result_bytes", count);
            manifest.put("metadata_sha256", HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(metadata)));
            manifest.put("result_sha256", actual);
            manifest.put("independent_sha256_matched", expected != null);
        } finally {
            Files.deleteIfExists(partial);
        }
    }

    private static long copy(InputStream source, Path destination, MessageDigest digest) throws IOException {
        try (var hashing = new DigestInputStream(source, digest);
             var file = Files.newOutputStream(destination)) {
            return hashing.transferTo(file);
        } catch (IOException e) {
            throw new IOException("Result transfer failed. Check connectivity, file access and available space before retrying.");
        }
    }

    private static Path readable(String value) throws IOException {
        Path path = Path.of(value);
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the selected readable job metadata and result files, then retry.");
        return path;
    }

    private static void validateName(String name) throws IOException {
        for (String part : name.split("/", -1)) {
            if (part.isBlank() || part.equals(".") || part.equals("..") || part.endsWith(".") || part.endsWith(" ")
                    || part.matches("(?i)(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\\..*)?")
                    || part.chars().anyMatch(c -> c < 32 || c == 127 || "\\:*?<>|\"".indexOf(c) >= 0))
                throw new IOException("Select an exact relative result name from outputParams, using safe filename components.");
        }
    }

    private static byte[] bounded(InputStream in) throws IOException {
        byte[] bytes = in.readNBytes(MAX_METADATA + 1);
        if (bytes.length > MAX_METADATA) throw new IOException("Job details exceed 16 MiB. Supply a saved job response with only id, state and outputParams.");
        return bytes;
    }

    private record Entry(String key, long bytes, int state, String application) {}

    private static Entry select(byte[] bytes, String job, String name, String provider, String expectedApplication) throws IOException {
        try {
            JsonObject metadata = JsonParser.parseString(new String(bytes, StandardCharsets.UTF_8)).getAsJsonObject();
            if (!job.equals(metadata.get("id").getAsString())) throw new IOException("The returned job ID differs from --job-id. Check the selected response.");
            int state = metadata.get("state").getAsBigDecimal().intValueExact();
            switch (state) {
                case 4, 8 -> { /* SUCCESS or SUCCESS_NOTIFIED */ }
                case 1, 2, 3 -> throw new VariantScoreAnalysis.Unavailable(provider+" has not finished exporting results. Retry after the job succeeds.");
                case 7, 10 -> throw new VariantScoreAnalysis.Unavailable("The job is retired or deleted. Restore an earlier saved job response and download.");
                case -1, 5, 6, 9 -> throw new IOException(provider+" reports a failed, dead or canceled job. Review its status in the original service.");
                default -> throw new IOException("Unrecognized "+provider+" job state. Check the response against the v2 API.");
            }
            JsonElement label = metadata.get("application");
            String application = label != null && label.isJsonPrimitive() && label.getAsJsonPrimitive().isString()
                    ? label.getAsString() : null;
            if (expectedApplication != null && !expectedApplication.equals(application))
                throw new IOException("The job application label differs from --expected-application or is missing. Restore the matching unedited job details.");
            Entry found = null;
            for (JsonElement group : metadata.getAsJsonArray("outputParams")) {
                JsonElement files = group.getAsJsonObject().get("files");
                if (files == null || files.isJsonNull()) continue;
                for (JsonElement element : files.getAsJsonArray()) {
                    var file = element.getAsJsonObject();
                    if (!name.equals(file.get("name").getAsString())) continue;
                    if (found != null) throw new IOException("The job lists the same result name more than once. Inspect its output groups.");
                    String key = file.get("hash").getAsString();
                    if (!key.matches("[A-Za-z0-9_-]{1,256}")) throw new IOException("Invalid download identifier in job metadata. Obtain fresh v2 job details.");
                    var size = BYTES.matcher(file.get("size").getAsString().trim());
                    found = new Entry(key, size.matches() ? Long.parseLong(size.group(1)) : -1, state, application);
                }
            }
            if (found == null) throw new VariantScoreAnalysis.Unavailable("The job does not list the requested --file. Select its exact outputParams filename, including subdirectories.");
            return found;
        } catch (RuntimeException e) {
            throw new IOException("Malformed v2 job response. Provide the JSON object with id, state and outputParams[].files[].");
        }
    }

    private record Reply(HttpURLConnection connection, InputStream body, long length, boolean html) implements AutoCloseable {
        public void close() throws IOException {
            try { body.close(); } finally { connection.disconnect(); }
        }
    }

    private static Reply get(URI origin, String path, String token, boolean json, String provider) throws IOException {
        URI uri;
        try { uri = origin.resolve(new URI(null, null, path, null)); }
        catch (URISyntaxException e) { throw new IOException("Invalid "+provider+" result filename."); }
        for (int hop = 0; hop < 5; hop++) {
            HttpURLConnection request = (HttpURLConnection) uri.toURL().openConnection();
            request.setInstanceFollowRedirects(false);
            request.setUseCaches(false);
            request.setConnectTimeout(20_000);
            request.setReadTimeout(120_000);
            request.setRequestProperty("X-Auth-Token", token);
            request.setRequestProperty("Accept", json ? "application/json" : "*/*");
            boolean handedOff = false;
            try {
                int status;
                try { status = request.getResponseCode(); }
                catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot reach "+provider+". Check service availability and retry, or use a saved response."); }
                if (status == 200) {
                    var result = new Reply(request, request.getInputStream(), request.getContentLengthLong(),
                            String.valueOf(request.getContentType()).toLowerCase(java.util.Locale.ROOT).startsWith("text/html"));
                    handedOff = true;
                    return result;
                }
                if (Set.of(301, 302, 303, 307, 308).contains(status)) {
                    String location = request.getHeaderField("Location");
                    URI next;
                    try { next = location == null ? null : uri.resolve(location); }
                    catch (IllegalArgumentException e) { next = null; }
                    if (next == null || !origin.getScheme().equals(next.getScheme()) || !origin.getRawAuthority().equals(next.getRawAuthority())
                            || next.getFragment() != null)
                        throw new VariantScoreAnalysis.Unavailable("The service redirected outside the configured "+provider+" origin. Download through the official portal and use the saved-result mode.");
                    uri = next;
                    continue;
                }
                if (status == 401 || status == 403) throw new VariantScoreAnalysis.Unavailable(provider+" denied access. Check that the authorized token is current and owns this job.");
                if (status == 404 || status == 410) throw new VariantScoreAnalysis.Unavailable(provider+" could not locate this job or result. Verify the ID, or restore previously downloaded files.");
                if (status == 429 || status >= 500) throw new VariantScoreAnalysis.Unavailable(provider+" returned HTTP " + status + ". Retry later, respecting any service rate limit.");
                throw new IOException(provider+" returned HTTP " + status + ". Check the v2 job and selected result in the official portal.");
            } finally {
                if (!handedOff) request.disconnect();
            }
        }
        throw new IOException("Too many "+provider+" redirects. Verify the job in the official portal.");
    }
}
