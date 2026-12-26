/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.net.URI;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.GZIPInputStream;
import javax.net.ssl.HttpsURLConnection;
import org.apache.commons.compress.archivers.tar.TarArchiveInputStream;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** Prepare the P054 TensorFlow package without executing serialized objects. */
final class MedakaModel {
    private MedakaModel() {}

    private static final String NAME = "r941_min_sup_g507";
    private static final String ARCHIVE = NAME + "_model.tar.gz";
    private static final String URL = "https://media.githubusercontent.com/media/nanoporetech/medaka/"
            + "aa4da2429a5e32d02369ff0b67fad6edc6c4a94e/medaka/data/" + ARCHIVE;
    private static final int SIZE = 1_859_510;
    private static final String SHA = "96081dae2448b72f3a1d37e4842704f8bf13d0b1b64bc179985f8c729a46d4f7";

    private record Item(String path, int bytes, String sha) {}
    private static final List<Item> ITEMS = List.of(
            new Item("model", 0, null),
            new Item("model/variables", 0, null),
            new Item("model/variables/variables.data-00001-of-00002", 1621012,
                    "8adcc0c234a7e9293a659a38b49f3a88ccba028f2e5aa5934c4600db956cf51d"),
            new Item("model/variables/variables.index", 997,
                    "7c3e49c5dcc92f2dc8dbe0fbe32f57cb9d874e666caeacd4150ac56c7fa79613"),
            new Item("model/variables/variables.data-00000-of-00002", 6263,
                    "dc6ba3874038b7358fa82c06161396fb66bbc3197ed55c42098d859d28c4e042"),
            new Item("model/meta.pkl", 429,
                    "cbdfb32b88fe2b8e531520790fe76720559ab6ef91a21c932bc8da38c042e3de"),
            new Item("model/assets", 0, null),
            new Item("model/saved_model.pb", 4294470,
                    "0d5c9cd852f630a664effe4827c1e49dddd8283bf4f63513aa685448b0464484"));

    static final String HELP = """
            medaka (--archive FILE | --installed DIR | --download true) [--verify-only true] --out NEW
              Check or prepare the r941_min_sup_g507 TensorFlow model named in P054.
              Choose a local archive, the folder containing r941_min_sup_g507_model.tar.gz,
              or an explicit download from Oxford Nanopore's medaka 1.12.1 repository.
              The 1.4.4 release supplies the same bytes. No study software version is inferred.
              Default output includes models/r941_min_sup_g507_model.tar.gz. --verify-only true
              checks the contents without installing it. No consensus or longread_umi run.
              Missing prerequisites skip (3). Incorrect packages or arguments fail (2).
              Check WARNINGS.md and use a new directory when retrying.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args, Set.of("installed", "archive", "download", "out", "verify-only"));
            return VariantScoreAnalysis.execute("medaka", "model", o, out, err, (dir, manifest, notes) -> {
                int sources = (o.containsKey("installed") ? 1 : 0) + (o.containsKey("archive") ? 1 : 0)
                        + (o.containsKey("download") ? 1 : 0);
                if (sources != 1 || !bool(o, "download", true))
                    throw new IOException("Choose exactly one of --installed DIR, --archive FILE or --download true");
                boolean checkOnly = bool(o, "verify-only", false);
                byte[] data;
                if (o.containsKey("download")) {
                    data = download();
                    manifest.put("source", "download");
                } else {
                    Path file;
                    if (o.containsKey("installed")) {
                        Path root = Path.of(required(o, "installed")).toAbsolutePath().normalize();
                        if (Files.notExists(root)) throw new Unavailable("Restore --installed DIR containing " + ARCHIVE);
                        if (!Files.isDirectory(root)) throw new IOException("--installed requires a directory");
                        if (Path.of(required(o, "out")).toAbsolutePath().normalize().startsWith(root))
                            throw new IOException("Choose --out outside the supplied model directory");
                        file = root.resolve(ARCHIVE);
                        manifest.put("source", "installed");
                    } else {
                        file = Path.of(required(o, "archive"));
                        manifest.put("source", "archive");
                    }
                    if (Files.notExists(file, LinkOption.NOFOLLOW_LINKS))
                        throw new Unavailable("Supply the original archive " + ARCHIVE + " or allow --download true");
                    if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS))
                        throw new IOException("Supply a regular archive file without a symbolic link");
                    try (InputStream input = Files.newInputStream(file)) { data = input.readNBytes(SIZE + 1); }
                }
                if (data.length != SIZE || !SHA.equals(hex(sha().digest(data))))
                    throw new IOException("Restore the TensorFlow archive " + ARCHIVE + " from medaka 1.4.4 or 1.12.1."
                            + " Check for a Git LFS pointer or a PyTorch package.");
                String receipt = inspect(data);
                if (!checkOnly) {
                    Path target = Files.createDirectory(dir.resolve("models")).resolve(ARCHIVE);
                    Files.write(target, data, StandardOpenOption.CREATE_NEW);
                    if (!hash(target).equals(SHA)) throw new IOException("Written model archive failed verification");
                }
                Files.writeString(dir.resolve("model.tsv"), receipt);
                manifest.put("publisher_archive", URL);
                manifest.put("archive_sha256", SHA);
                manifest.put("archive_bytes", SIZE);
                manifest.put("model_id", NAME);
                manifest.put("verify_only", checkOnly);
                manifest.put("consensus_executed", false);
                notes.add("MODEL ONLY. P054 names r941_min_sup_g507. The software version and study file hash "
                        + "are unknown. Versions 1.4.4 and 1.12.1 supply identical TensorFlow model bytes. "
                        + "Skip the modified longread_umi workflow until its exact revision and inputs are available. "
                        + "No consensus was generated.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See medaka --help.");
            return 2;
        }
    }

    private static byte[] download() throws Unavailable {
        try {
            var connection = (HttpsURLConnection) URI.create(URL).toURL().openConnection();
            connection.setConnectTimeout(20_000);
            connection.setReadTimeout(60_000);
            connection.setInstanceFollowRedirects(false);
            try {
                if (connection.getResponseCode() != 200) throw new IOException("Publisher unavailable");
                try (var input = connection.getInputStream()) { return input.readNBytes(SIZE + 1); }
            } finally {
                connection.disconnect();
            }
        } catch (IOException e) {
            throw new Unavailable("Check network access or supply --archive " + ARCHIVE + " from " + URL);
        }
    }

    // Read only known bytes from the pinned package. No extraction or object deserialization.
    private static String inspect(byte[] data) throws IOException {
        var receipt = new StringBuilder("filename\tbytes\tsha256\n");
        try (var gzip = new GZIPInputStream(new ByteArrayInputStream(data));
             var tar = new TarArchiveInputStream(gzip)) {
            for (Item item : ITEMS) {
                var entry = tar.getNextEntry();
                boolean directory = item.sha() == null;
                String expected = directory ? item.path() + "/" : item.path();
                if (entry == null || !expected.equals(entry.getName()) || entry.getSize() != item.bytes()
                        || entry.isDirectory() != directory || entry.isLink() || entry.isSymbolicLink() || entry.isSparse())
                    throw new IOException("Unexpected layout. Restore " + ARCHIVE);
                if (directory) continue;
                if (!entry.isFile() || !hex(sha().digest(tar.readNBytes(item.bytes() + 1))).equals(item.sha()))
                    throw new IOException("File check failed for " + expected);
                receipt.append(expected).append('\t').append(item.bytes()).append('\t').append(item.sha()).append('\n');
            }
            if (tar.getNextEntry() != null) throw new IOException("Unexpected extra archive entry");
        }
        return receipt.toString();
    }

    private static MessageDigest sha() {
        try { return MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
    }

    private static String hex(byte[] data) { return HexFormat.of().formatHex(data); }
}
