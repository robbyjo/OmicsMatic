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

/** Independent acquisition and verification of the deprecated P110 Rerio model pair. */
final class RerioModel {
    private RerioModel() {}

    private static final String NAME = "res_dna_r941_min_modbases-all-context_v001";
    private static final String RELEASE = "46cfc0c4cd5e6d60cd47512f6b0a7b52c06cda03";
    private static final String REPO = "https://github.com/nanoporetech/rerio/blob/" + RELEASE + "/";
    private static final String URL = "https://nanoporetech.box.com/shared/static/5siqked80fcxchtdq7m45odhsw1580o1.tgz";
    private static final String DIGEST = "726c04e0c97ecddb3f57db2fb419e07c986ce0b872120effb5a94726b5120887";
    private static final int BYTES = 29_160_486;
    private record Member(String filename, int bytes, String sha256) {}
    private static final List<Member> FILES = List.of(
            new Member(NAME + ".cfg", 1085, "9989a182c26d56d6a16205a2df7af4b88b0e9e12c7f0f9860c34bb6e54051731"),
            new Member(NAME + ".jsn", 145_550_860, "0b1ac3d78e1f5b9b8309c98725da880d85a9795060fb454124f6e637d04eba7a"));

    static final String HELP = """
            rerio (--archive FILE.tgz | --installed DIR | --download true) --research-use true
                  [--verify-only true] --out NEW
              Obtain or verify the P110 R9.4.1 all-context research model. No basecaller runs.
              Supply a local archive, the directory containing both model files, or explicitly
              request the pinned vendor download. Local input never triggers a network request.
              Only confirm --research-use true for permitted internal research with Oxford
              Nanopore data. Review the license before use. Keep models private.
              The default writes a checked pair under basecall_models. --verify-only true
              writes the verification receipt without copying or installing model files.
              Read WARNINGS.md. A missing prerequisite skips the operation (3). A malformed
              package fails it (2). Retry with a fresh output directory.
            """ + REPO + "LICENSE.txt\n";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args, Set.of("installed", "archive", "download", "out", "verify-only", "research-use"));
            return VariantScoreAnalysis.execute("Rerio", "model", o, out, err, (dir, manifest, notes) -> {
                if (!bool(o, "research-use", false))
                    throw new Unavailable("Review " + REPO + "LICENSE.txt and supply --research-use true only "
                            + "for permitted internal research with Oxford Nanopore data");
                int sources = (o.containsKey("installed") ? 1 : 0) + (o.containsKey("archive") ? 1 : 0)
                        + (o.containsKey("download") ? 1 : 0);
                if (sources != 1 || !bool(o, "download", true))
                    throw new IOException("Choose exactly one of --installed DIR, --archive FILE or --download true");
                boolean checkOnly = bool(o, "verify-only", false);
                Path output = checkOnly ? null : Files.createDirectory(dir.resolve("basecall_models"));
                manifest.put("model_id", NAME);
                manifest.put("license", REPO + "LICENSE.txt");
                manifest.put("model_pointer", REPO + "basecall_models/" + NAME);
                manifest.put("publisher_archive", URL);
                manifest.put("basecaller_executed", false);
                manifest.put("verify_only", checkOnly);
                if (o.containsKey("installed")) {
                    Path root = Path.of(required(o, "installed")).toAbsolutePath().normalize();
                    if (!Files.isDirectory(root)) throw new Unavailable("Supply --installed DIR containing both model files");
                    if (Path.of(required(o, "out")).toAbsolutePath().normalize().startsWith(root))
                        throw new IOException("Choose --out outside the supplied model directory");
                    manifest.put("source", "installed");
                    for (Member m : FILES) {
                        Path file = root.resolve(m.filename());
                        if (!Files.exists(file)) throw new Unavailable("Restore the missing Rerio file " + file);
                        if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || Files.size(file) != m.bytes())
                            throw new IOException("Check the file type and size for " + m.filename());
                        try (var stream = Files.newInputStream(file)) { verify(stream, m, output); }
                    }
                } else {
                    byte[] data;
                    if (o.containsKey("archive")) {
                        Path file = Path.of(required(o, "archive"));
                        if (!Files.isRegularFile(file)) throw new Unavailable("Restore --archive " + file);
                        try (var stream = Files.newInputStream(file)) { data = readArchive(stream); }
                        manifest.put("source", "archive");
                    } else {
                        data = download();
                        manifest.put("source", "download");
                    }
                    if (data.length != BYTES || !hex(sha().digest(data)).equals(DIGEST))
                        throw new IOException("The archive differs from the pinned Rerio release. Restore the original "
                                + NAME + ".tgz from " + REPO + "basecall_models/" + NAME);
                    manifest.put("archive_sha256", DIGEST);
                    manifest.put("archive_bytes", BYTES);
                    unpack(data, output);
                }
                var receipt = new StringBuilder("filename\tbytes\tsha256\n");
                for (Member m : FILES) {
                    if (output != null && !hash(output.resolve(m.filename())).equals(m.sha256()))
                        throw new IOException("Written model verification failed for " + m.filename());
                    receipt.append(m.filename()).append('\t').append(m.bytes()).append('\t').append(m.sha256()).append('\n');
                }
                Files.writeString(dir.resolve("model.tsv"), receipt);
                notes.add("MODEL ONLY. Rerio marks this R9.4.1 model deprecated and lists Guppy 3.5.1 as tested. "
                        + "P110 reported Guppy 6.5.7. Skip base calling without a separately authorized compatible "
                        + "installation, eligible data and reference. No Guppy run or modification calls were verified.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See rerio --help.");
            return 2;
        }
    }

    // Verify the whole compressed payload before parsing. Archive names are never output paths.
    private static byte[] readArchive(InputStream in) throws IOException {
        return in.readNBytes(BYTES + 1);
    }

    private static byte[] download() throws Unavailable {
        URI target = URI.create(URL);
        try {
            for (int hop = 0; hop < 7; hop++) {
                String host = target.getHost();
                if (!"https".equalsIgnoreCase(target.getScheme()) || host == null || target.getUserInfo() != null
                        || (target.getPort() != -1 && target.getPort() != 443)
                        || !(host.endsWith(".box.com") || host.endsWith(".boxcloud.com")))
                    throw new IOException("Unexpected publisher redirect");
                var connection = (HttpsURLConnection) target.toURL().openConnection();
                connection.setInstanceFollowRedirects(false);
                connection.setConnectTimeout(20_000);
                connection.setReadTimeout(90_000);
                connection.setUseCaches(false);
                try {
                    int status = connection.getResponseCode();
                    if (Set.of(301, 302, 303, 307, 308).contains(status)) {
                        String location = connection.getHeaderField("Location");
                        if (location == null) throw new IOException("Missing publisher redirect");
                        target = target.resolve(location);
                        continue;
                    }
                    if (status != 200) throw new IOException("HTTP " + status);
                    try (var stream = connection.getInputStream()) { return readArchive(stream); }
                } finally {
                    connection.disconnect();
                }
            }
        } catch (IOException | IllegalArgumentException e) {
            // Redirect locations can contain temporary authorization parameters.
            throw new Unavailable("Rerio download unavailable. Check network access or supply --archive "
                    + NAME + ".tgz from the official repository");
        }
        throw new Unavailable("Too many publisher redirects. Supply --archive " + NAME + ".tgz");
    }

    private static void unpack(byte[] data, Path output) throws IOException {
        try (var gzip = new GZIPInputStream(new ByteArrayInputStream(data));
             var tar = new TarArchiveInputStream(gzip)) {
            for (Member member : FILES) {
                var entry = tar.getNextEntry();
                if (entry == null || !entry.getName().equals(member.filename()) || !entry.isFile()
                        || entry.isLink() || entry.isSymbolicLink() || entry.isSparse() || entry.getSize() != member.bytes())
                    throw new IOException("Unexpected archive member. Restore " + NAME + ".tgz");
                verify(tar, member, output);
            }
            if (tar.getNextEntry() != null) throw new IOException("Unexpected extra model archive member");
        }
    }

    private static void verify(InputStream input, Member member, Path output) throws IOException {
        MessageDigest digest = sha();
        try (var dest = output == null ? OutputStream.nullOutputStream()
                : Files.newOutputStream(output.resolve(member.filename()), StandardOpenOption.CREATE_NEW)) {
            var buffer = new byte[65536];
            int total = 0;
            for (int n; (n = input.read(buffer)) != -1;) {
                total += n;
                if (total > member.bytes()) throw new IOException("Excess bytes for " + member.filename());
                digest.update(buffer, 0, n);
                dest.write(buffer, 0, n);
            }
            if (total != member.bytes() || !hex(digest.digest()).equals(member.sha256()))
                throw new IOException("Model file differs from the pinned " + member.filename() + ". Restore the release pair");
        }
    }

    private static MessageDigest sha() {
        try { return MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
    }

    private static String hex(byte[] data) { return HexFormat.of().formatHex(data); }
}
