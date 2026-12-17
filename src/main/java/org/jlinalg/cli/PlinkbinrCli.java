/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Local, read-only equivalent of plinkbinr::get_plink_exe() for one R library. */
final class PlinkbinrCli {
    private PlinkbinrCli() {}

    private static final String COMMIT = "fd2a23a7b47fa3f01476af9515e2e49bf366ea76";
    private static final Map<String,String> CHECKSUMS = Map.of(
            "Windows", "a29f76abe1fc61026922116d262373b529b75b4a1333e0e4d543b031454cb647",
            "Darwin", "debaa605d05498b40d4fdbb12cde1cdacfd74775a42633bea2c44306ba175c89",
            "Linux", "6e0c01bec5cb8a0d3d9d089492c545a5cbc4c8122f7b75a3f7523684855085d0");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    plinkbinr locate --library R_LIBRARY --out NEW
                    Give the R library directory that contains the installed plinkbinr package.
                    Check plink.tsv for the host platform, PLINK path and SHA-256. PLINK is never run.
                    SKIP3 means a missing package or unsupported system. Install only if permitted.
                    FAIL2 means a bad package or argument. Read WARNINGS.md and correct it before use.
                    See docs/literature/plinkbinr.md for the reference checksums and scope.""");
            return 0;
        }
        try {
            if (!args[0].equals("locate")) throw new IllegalArgumentException("Select locate");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("library", "out"));
            return VariantScoreAnalysis.execute("plinkbinr", "locate", options, out, err,
                    (dir, manifest, warnings) -> locate(Path.of(FollowupSupport.required(options, "library")),
                            dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See plinkbinr --help.");
            return 2;
        }
    }

    // R Sys.info()["sysname"] supplies a different identifier from Java on macOS and Windows.
    static String platform(String os) throws VariantScoreAnalysis.Unavailable {
        if (os.startsWith("Windows")) return "Windows";
        if (os.equals("Mac OS X") || os.equals("Darwin")) return "Darwin";
        if (os.equals("Linux")) return "Linux";
        throw new VariantScoreAnalysis.Unavailable("No bundled PLINK for " + os
                + ". Supply a compatible binary separately to the downstream analysis");
    }

    static String binaryName(String system) {
        return "plink_" + system + (system.equals("Windows") ? ".exe" : "");
    }

    private static String field(List<String> lines, String key) throws IOException {
        var values = lines.stream().filter(s -> s.startsWith(key + ":"))
                .map(s -> s.substring(key.length() + 1).strip()).toList();
        if (values.size() != 1 || values.get(0).isBlank())
            throw new IOException("Expected one " + key + " field in plinkbinr/DESCRIPTION");
        return values.get(0);
    }

    private static void locate(Path library, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String system = platform(System.getProperty("os.name"));
        Path pkg = library.toAbsolutePath().resolve("plinkbinr");
        Path desc = pkg.resolve("DESCRIPTION");
        if (!Files.isRegularFile(desc))
            throw new VariantScoreAnalysis.Unavailable("Missing " + desc
                    + ". Set --library to its R library or install plinkbinr there only if permitted");
        var lines = Files.readAllLines(desc);
        if (!field(lines, "Package").equals("plinkbinr"))
            throw new IOException("Wrong R package in " + desc + ". Check --library");
        String version = field(lines, "Version");
        Path binary = pkg.resolve("bin").resolve(binaryName(system));
        if (!Files.isRegularFile(binary))
            throw new VariantScoreAnalysis.Unavailable("Missing installed binary " + binary
                    + ". Check the R library or reinstall plinkbinr only if permitted");
        binary = binary.toRealPath();
        if (Files.size(binary) == 0) throw new IOException("Empty PLINK file. Replace the incomplete package");
        String hash = FollowupSupport.hash(binary);
        boolean match = hash.equals(CHECKSUMS.get(system));
        if (!match || !version.equals("0.0.0.9000"))
            warnings.add("The PLINK checksum or package version differs from the checked plinkbinr snapshot "
                    + COMMIT + ". Verify the installation and binary source before use.");
        if (!Files.isExecutable(binary))
            warnings.add("The file is not executable. Use an installation permitted to run on this host.");
        manifest.put("reference_commit", COMMIT);
        manifest.put("reference_binary_sha256", CHECKSUMS.get(system));
        manifest.put("description_sha256", FollowupSupport.hash(desc));
        manifest.put("binary_executed", false);
        try (var table = VariantScoreAnalysis.output(dir, "plink.tsv",
                "platform", "package_version", "path", "sha256", "matches_reference_binary")) {
            table.printRecord(system, version, binary, hash, match);
        }
    }
}
