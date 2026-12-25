/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import com.google.gson.stream.JsonReader;
import java.io.*;
import java.net.URI;
import java.net.http.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.time.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** Read pinned PUG REST records, or explicitly request public numeric compound IDs. */
final class PubChemRecords {
    private static final String ROOT = "https://pubchem.ncbi.nlm.nih.gov/rest/";
    private static final String PROPS = "property/Title,MolecularFormula,MonoisotopicMass,ExactMass,MolecularWeight,IUPACName";
    private static final int LIMIT = 64 * 1024 * 1024;
    private final Path directory;
    private final Path snapshot;
    private final HttpClient client;
    private final List<Pin> files = new ArrayList<>();
    private final List<Map<String,String>> queries = new ArrayList<>();
    private final Map<String,JsonObject> properties = new HashMap<>();
    private final Map<String,List<String>> synonyms = new HashMap<>();
    private final Map<String,PubChemTaxonomy.Review> taxonomy = new LinkedHashMap<>();

    PubChemRecords(String reference, Path snapshot) {
        directory = reference.equals("live") ? null : Path.of(reference);
        this.snapshot = snapshot;
        if (directory != null && snapshot != null)
            throw new IllegalArgumentException("Use --snapshot true only with --reference live");
        client = directory != null ? null : HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(15)).build();
    }

    JsonObject property(String cid) { return properties.get(cid); }
    List<String> aliases(String cid) { return synonyms.get(cid); }
    Map<String,PubChemTaxonomy.Review> taxonomy() { return taxonomy; }

    void read(List<String> ids, boolean includeTaxonomy, Map<String,Object> meta) throws Exception {
        if (ids.stream().anyMatch(cid -> !valid(cid))) throw new IOException("Invalid CID in request");
        if (includeTaxonomy && directory == null && ids.size() > 32)
            throw new IOException("Select at most 32 unique CIDs for live taxonomy review or supply a local snapshot");
        for (boolean names : new boolean[]{false, true}) {
            String file = names ? "synonyms.json" : "properties.json";
            String outer = names ? "InformationList" : "PropertyTable";
            String key = names ? "Information" : "Properties";
            JsonArray rows = new JsonArray();
            if (directory != null) {
                rows = table(local(file), outer, key);
            } else {
                for (int start = 0; start < ids.size(); start += 32) {
                    var batch = ids.subList(start, Math.min(start + 32, ids.size()));
                    var doc = request("pug/compound/cid/" + String.join(",", batch) + "/"
                            + (names ? "synonyms" : PROPS) + "/JSON");
                    if (doc == null) continue;
                    for (var item : table(doc, outer, key)) {
                        if (!batch.contains(cid(item))) throw new IOException("Unrequested CID in " + file);
                        rows.add(item);
                    }
                }
                if (snapshot != null) {
                    var root = new JsonObject();
                    var body = new JsonObject();
                    body.add(key, rows);
                    root.add(outer, body);
                    save(file, root);
                }
            }
            for (var row : rows) {
                String id = cid(row);
                var obj = row.getAsJsonObject();
                if (names) {
                    var values = new ArrayList<String>();
                    if (obj.has("Synonym")) {
                        if (!obj.get("Synonym").isJsonArray()) throw new IOException("Malformed synonym list for " + id);
                        for (var value : obj.getAsJsonArray("Synonym")) {
                            if (!value.isJsonPrimitive() || !value.getAsJsonPrimitive().isString())
                                throw new IOException("Malformed synonym for " + id);
                            values.add(value.getAsString());
                        }
                    }
                    if (synonyms.putIfAbsent(id, List.copyOf(values)) != null) throw new IOException("Duplicate synonym CID " + id);
                } else if (properties.putIfAbsent(id, obj) != null) throw new IOException("Duplicate property CID " + id);
            }
        }
        if (includeTaxonomy) for (String id : ids) {
            if (!properties.containsKey(id)) continue;
            String file = "taxonomy/" + id + ".json";
            var doc = directory == null ? request("pug_view/data/compound/" + id + "/JSON") : local(file);
            if (doc == null) throw new Unavailable("No PUG View record for CID " + id + ". Retry without --taxonomy or supply " + file);
            taxonomy.put(id, PubChemTaxonomy.review(id, doc));
            if (snapshot != null) save(file, doc);
        }
        meta.put("pubchem_requests", queries);
        meta.put("reference_files", files.stream().map(p -> Map.of("path", p.path().toString(), "sha256", p.sha256())).toList());
        for (var file : files) file.check();
    }

    static boolean valid(String id) { return id.matches("[1-9][0-9]{0,9}"); }

    private static String cid(JsonElement row) throws IOException {
        if (!row.isJsonObject() || !row.getAsJsonObject().has("CID"))
            throw new IOException("Missing PubChem CID");
        var value = row.getAsJsonObject().get("CID");
        if (!value.isJsonPrimitive() || !valid(value.getAsString())) throw new IOException("Bad PubChem CID");
        return value.getAsString();
    }

    private static JsonArray table(JsonObject doc, String outer, String key) throws IOException {
        if (!doc.has(outer) || !doc.get(outer).isJsonObject()
                || !doc.getAsJsonObject(outer).has(key) || !doc.getAsJsonObject(outer).get(key).isJsonArray())
            throw new IOException("Expected PubChem " + outer + "." + key);
        return doc.getAsJsonObject(outer).getAsJsonArray(key);
    }

    private void save(String file, JsonObject doc) throws IOException {
        Path path = snapshot.resolve(file);
        Files.createDirectories(path.getParent());
        Files.writeString(path, doc.toString() + "\n", StandardOpenOption.CREATE_NEW);
    }

    private JsonObject local(String file) throws IOException {
        var pin = Pin.read(directory.resolve(file));
        files.add(pin);
        if (pin.initial().size() > LIMIT) throw new IOException("Split reference files above 64 MiB");
        return parse(Files.readString(pin.path()));
    }

    private static JsonObject parse(String data) throws IOException {
        try (var reader = new JsonReader(new StringReader(data))) {
            reader.setStrictness(Strictness.STRICT);
            var json = JsonParser.parseReader(reader);
            if (!json.isJsonObject() || reader.peek() != com.google.gson.stream.JsonToken.END_DOCUMENT)
                throw new IOException("Expected a single PubChem JSON object");
            return json.getAsJsonObject();
        }
    }

    private JsonObject request(String path) throws Exception {
        String url = ROOT + path;
        var request = HttpRequest.newBuilder(URI.create(url)).timeout(Duration.ofSeconds(60))
                .header("User-Agent", "OmicsMatic study validation (https://github.com/robbyjo/OmicsMatic)").GET().build();
        String reason = "";
        for (int attempt = 0; attempt < 4; attempt++) {
            Thread.sleep(attempt == 0 ? 375 : 1000L << (attempt - 1));
            HttpResponse<byte[]> response;
            try {
                response = client.send(request, HttpResponse.BodyHandlers.ofByteArray());
            } catch (IOException ex) {
                reason = ex.toString();
                continue;
            }
            int code = response.statusCode();
            byte[] bytes = response.body();
            reason = "HTTP " + code;
            if (code == 429 || code >= 500) continue;
            if (code != 200 && code != 404) break;
            if (bytes.length > LIMIT) throw new IOException("PubChem response exceeds 64 MiB");
            if (!response.headers().firstValue("content-type").orElse("").contains("json")) break;
            var data = parse(new String(bytes, StandardCharsets.UTF_8));
            queries.add(Map.of("url", url, "utc", Instant.now().toString(), "status", Integer.toString(code),
                    "sha256", HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes))));
            if (code == 200) return data;
            if (data.has("Fault") && data.get("Fault").isJsonObject()
                    && new JsonPrimitive("PUGREST.NotFound").equals(data.getAsJsonObject("Fault").get("Code"))) return null;
            break;
        }
        throw new Unavailable("PubChem unavailable (" + reason + "). Retry later or pass --reference DIR with saved JSON");
    }
}
