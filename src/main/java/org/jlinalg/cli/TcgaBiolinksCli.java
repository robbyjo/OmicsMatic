/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.net.URI;
import java.net.URLEncoder;
import java.net.http.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.time.Duration;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Public TCGA-COAD expression retrieval. Only current, open STAR gene counts are admitted. */
final class TcgaBiolinksCli {
    private TcgaBiolinksCli() {}
    private static final String API = "https://api.gdc.cancer.gov/";
    private static final String UUID_RE = "[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}";
    private static final int LIMIT = 5000;
    private static final Map<String,String> FILTER = new TreeMap<>(Map.of(
            "cases.project.project_id", "TCGA-COAD",
            "files.data_category", "Transcriptome Profiling",
            "files.data_type", "Gene Expression Quantification",
            "files.experimental_strategy", "RNA-Seq",
            "files.analysis.workflow_type", "STAR - Counts",
            "files.access", "open"));
    private static final String HELP = """
            tcgabiolinks manifest --out NEW [--response COMPLETE_GDC_JSON]
              Query open TCGA-COAD STAR counts or replay a complete files response.
              Inspect manifest.tsv and samples.tsv before choosing a download.
            tcgabiolinks download --manifest manifest.tsv --id FILE_UUID|all --out NEW
              Explicit selection required. Rechecks current open membership, byte counts and GDC MD5.
              --timeout 180 sets the request timeout in seconds. No credentials or R installation needed.
              R046 used TCGAbiolinks 2.18.0. Historical query choices are unavailable.
              SKIP3. Restore missing files or network access. FAIL2. Check data and refresh stale manifests.
              Use a new output directory. See docs/literature/tcgabiolinks.md.
            """;

    record Entry(String id, String filename, String md5, long size, String state) {
        Entry {
            if (!id.matches(UUID_RE) || !filename.matches("[a-zA-Z0-9_-][a-zA-Z0-9_.-]*[.]tsv")
                    || !md5.matches("[a-f0-9]{32}") || size < 1 || !state.equals("released"))
                throw new IllegalArgumentException("Check UUID, filename, MD5, size and release status in the GDC manifest");
        }
    }
    record Hit(Entry entry, String types) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "manifest" -> Set.of("response","out","timeout");
                case "download" -> Set.of("manifest","id","out","timeout");
                default -> throw new IllegalArgumentException("Choose manifest or download");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("tcgabiolinks", args[0], o, out, err, (dir,m,w) -> {
                int timeout = FollowupSupport.integer(o,"timeout",180,1,3600);
                boolean download = args[0].equals("download");
                var source = download ? input(o,"manifest") : o.containsKey("response") ? input(o,"response") : null;
                String selection = download ? FollowupSupport.required(o, "id") : "";
                List<Entry> requested = download ? select(source.path(), selection) : List.of();
                var client = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(timeout)).build();
                Path snapshot = dir.resolve("gdc-files.json");
                if (download || source == null) {
                    byte[] response = request(client, query(), timeout);
                    Files.write(snapshot, response);
                    m.put("request", query().toString());
                } else {
                    Files.copy(source.path(), snapshot);
                    m.put("offline_replay", true);
                }
                var live = parse(Files.readString(snapshot));
                if (live.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No matching files. Check the GDC release and workflow");
                m.put("response_sha256", FollowupSupport.hash(snapshot));
                m.put("filters", FILTER);
                m.put("available",live.size());
                if (download) {
                    for (Entry e : requested) if (!live.containsKey(e.id) || !live.get(e.id).entry.equals(e))
                        throw new IOException("Stale or inconsistent entry " + e.id + ". Generate a fresh manifest");
                } else requested = live.values().stream().map(Hit::entry).toList();
                long bytes = 0;
                try (var files = output(dir,"manifest.tsv","id","filename","md5","size","state");
                     var samples = output(dir,"samples.tsv","id","sample_type")) {
                    for (var e : requested) {
                        bytes = Math.addExact(bytes, e.size);
                        files.printRecord(e.id,e.filename,e.md5,e.size,e.state);
                        samples.printRecord(e.id,live.get(e.id).types);
                    }
                }
                m.put("selected", requested.size());
                m.put("total_file_bytes",bytes);
                if (download) {
                    if (Files.getFileStore(dir).getUsableSpace() < bytes)
                        throw new VariantScoreAnalysis.Unavailable("Free at least " + bytes + " bytes or select one file");
                    Path destination = Files.createDirectory(dir.resolve("files"));
                    try (var ledger = output(dir,"downloads.tsv","id","file","size","md5","sha256")) {
                        for (Entry e : requested) {
                            byte[] contents = request(client, URI.create(API + "data/" + e.id), timeout);
                            verify(e,contents);
                            Path target = Files.createDirectory(destination.resolve(e.id)).resolve(e.filename);
                            Files.write(target, contents, StandardOpenOption.CREATE_NEW);
                            String hash = FollowupSupport.hash(target);
                            if (!hash.equals(hex("SHA-256",contents))) throw new IOException("Local readback failed for " + e.id);
                            ledger.printRecord(e.id,"files/" + e.id + "/" + e.filename,e.size,e.md5,hash);
                        }
                    }
                }
                if (source != null) {
                    source.check();
                    m.put("input_sha256", source.sha256());
                }
                w.add("WARNING. Current open STAR workflow. Review samples.tsv for tumor and normal material. The historical R046 file list and preparation are unverified.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See tcgabiolinks --help.");
            return 2;
        }
    }

    static URI query() {
        var content = new JsonArray();
        FILTER.forEach((k,v) -> {
            var term = new JsonObject();
            term.addProperty("op","in");
            var spec = new JsonObject();
            spec.addProperty("field",k);
            spec.add("value",new Gson().toJsonTree(List.of(v)));
            term.add("content",spec);
            content.add(term);
        });
        var filters = new JsonObject();
        filters.addProperty("op","and");
        filters.add("content",content);
        return URI.create(API + "files?filters=" + URLEncoder.encode(filters.toString(),StandardCharsets.UTF_8)
                + "&fields=file_id,file_name,md5sum,file_size,state,access,analysis.workflow_type,data_category,"
                + "data_type,experimental_strategy,cases.project.project_id,cases.samples.sample_type&size=" + LIMIT);
    }

    static Map<String,Hit> parse(String json) throws IOException {
        Map<String,Hit> index = new TreeMap<>();
        try {
            var root = JsonParser.parseString(json).getAsJsonObject();
            if (root.has("warnings") && root.getAsJsonObject("warnings").size() != 0)
                throw new IOException("GDC returned warnings. Check field names and filters");
            var data = root.getAsJsonObject("data");
            var page = data.getAsJsonObject("pagination");
            var hits = data.getAsJsonArray("hits");
            if (page.get("from").getAsLong() != 0 || hits.size() != page.get("count").getAsLong()
                    || page.get("total").getAsLong() != hits.size() || hits.size() > LIMIT)
                throw new IOException("Incomplete GDC response. Supply one complete page of up to " + LIMIT + " files");
            for (var value : hits) {
                var row = value.getAsJsonObject();
                for (var spec : FILTER.entrySet()) {
                    String field = spec.getKey();
                    if (field.startsWith("cases.")) continue;
                    String actual = field.equals("files.analysis.workflow_type")
                            ? row.getAsJsonObject("analysis").get("workflow_type").getAsString()
                            : row.get(field.substring(6)).getAsString();
                    if (!actual.equals(spec.getValue())) throw new IOException("Unexpected " + field + " in GDC response");
                }
                var types = new TreeSet<String>();
                for (var item : row.getAsJsonArray("cases")) {
                    var c = item.getAsJsonObject();
                    if (!c.getAsJsonObject("project").get("project_id").getAsString().equals("TCGA-COAD"))
                        throw new IOException("Use TCGA-COAD files only");
                    for (var sample : c.getAsJsonArray("samples")) {
                        String type = sample.getAsJsonObject().get("sample_type").getAsString();
                        if (type.isBlank()) throw new IOException("Missing GDC sample type");
                        types.add(type);
                    }
                }
                if (types.isEmpty()) throw new IOException("Expected sample types for every file");
                var e = new Entry(row.get("file_id").getAsString(), row.get("file_name").getAsString(),
                        row.get("md5sum").getAsString(), Long.parseLong(row.get("file_size").getAsString()),
                        row.get("state").getAsString());
                if (index.put(e.id, new Hit(e, String.join("|",types))) != null)
                    throw new IOException("Duplicate GDC file " + e.id);
            }
            return index;
        } catch (RuntimeException ex) {
            throw new IOException("Check the GDC files JSON and requested fields. " + ex.getMessage(), ex);
        }
    }

    static List<Entry> select(Path path, String id) throws IOException {
        var seen = new HashSet<String>();
        var result = new ArrayList<Entry>();
        try (var t = open(path, "id","filename","md5","size","state")) {
            for (var row : t) {
                var e = new Entry(field(row,"id"),field(row,"filename"),field(row,"md5"),
                        Long.parseLong(field(row,"size")),field(row,"state"));
                if (!seen.add(e.id)) throw new IOException("Duplicate manifest ID " + e.id);
                if (id.equals("all") || id.equals(e.id)) result.add(e);
            }
        }
        if (result.isEmpty()) throw new IOException("Select an ID from a nonempty manifest");
        return result;
    }

    private static byte[] request(HttpClient client, URI uri, int timeout) throws Exception {
        var request = HttpRequest.newBuilder(uri).timeout(Duration.ofSeconds(timeout)).GET().build();
        HttpResponse<byte[]> response;
        try {
            response = client.send(request, HttpResponse.BodyHandlers.ofByteArray());
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Check public GDC access or increase --timeout. " + e.getMessage());
        }
        int status = response.statusCode();
        if (status == 403 || status == 404 || status == 429 || status >= 500)
            throw new VariantScoreAnalysis.Unavailable("GDC HTTP " + status + ". Check availability and refresh the manifest before retrying");
        if (status != 200) throw new IOException("GDC HTTP " + status + ". Inspect query and file availability");
        return response.body();
    }

    private static String hex(String algorithm, byte[] bytes) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance(algorithm).digest(bytes));
    }

    static void verify(Entry e, byte[] bytes) throws Exception {
        if (bytes.length != e.size || !e.md5.equals(hex("MD5", bytes)))
            throw new IOException("GDC size or MD5 mismatch for " + e.id + ". Refresh the manifest and retry");
    }
}
