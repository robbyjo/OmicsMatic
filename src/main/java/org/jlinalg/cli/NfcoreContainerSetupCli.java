/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.Map;

/** Export a complete independently usable setup kit; never installs a runtime. */
public final class NfcoreContainerSetupCli {
    private static final String BASE = "/org/jlinalg/omics/nfcore-container-setup/";
    private static final String ACTION = "SKIP3/exit3 from setup means dependent analysis is skipped: supply the exact permitted Linux prerequisites and use explicit install/download flags. "
        + "FAIL2/exit2 means integrity, capacity or execution failure: inspect WARNINGS.md, FAILURE.json and process traces, correct the cause and retry NEW paths. "
        + "Run python3 prepare_runtime.py --plan first. Never enable WSL or change host security settings to pass setup. "
        + "This kit prepares only the exact original350-entry container provider; engine/source/images/references and complete analysis qualification remain separate. No catalog credit.";
    private record Resource(String source, int bytes, String sha256) { }
    private static final Map<String, Resource> RESOURCES = Map.of(
        "prepare_runtime.py", new Resource(BASE + "prepare_runtime.py", 18066, "ca2cf4ea528c0b0a5c326950538e28e7bcdf9e2bcafd57a1af06e41e591e63dc"),
        "LOCK.json", new Resource(BASE + "LOCK.json", 8108, "ea62ee9bcc3635d10f744fd780256e94ed78d737af766baa70b9d7596d7aecbd"),
        "REPOSITORY-SNAPSHOT.json.gz", new Resource(BASE + "REPOSITORY-SNAPSHOT.json.gz", 265761, "5251e20479baa20a5fbd25b1fe482a615058373f18cc6700dcd5cf34db8b1e0a"),
        "runtime-inventory.json", new Resource("/org/jlinalg/omics/nfcore-deseq126/runtime-inventory.json", 60641, "ac8d0d9c991dba63e79b526f39ae95ec23d0923b2629bb362b3fee14b582d3ec"));

    private NfcoreContainerSetupCli() { }

    public static void main(String[] args) {
        System.exit(run(args, System.out, System.err));
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.println("NfcoreContainerSetupCli --export-setup NEW_DIRECTORY");
            out.println("Exports four pinned inputs, warnings and a complete export marker; no installation or analysis.");
            out.println(ACTION); return 0;
        }
        try {
            if (args.length != 2 || !args[0].equals("--export-setup")) throw new IOException("Use --help or --export-setup NEW_DIRECTORY");
            Path target = Path.of(args[1]).toAbsolutePath().normalize();
            if (Files.exists(target, LinkOption.NOFOLLOW_LINKS) || target.getParent() == null
                || !target.getParent().toRealPath().equals(target.getParent())) throw new IOException("NEW directory with an existing canonical parent required; no overwrite");
            var payload = new LinkedHashMap<String, byte[]>();
            for (var entry : new java.util.TreeMap<>(RESOURCES).entrySet()) {
                Resource expected = entry.getValue(); byte[] raw;
                try (var stream = NfcoreContainerSetupCli.class.getResourceAsStream(expected.source())) {
                    if (stream == null) throw new IOException("Missing packaged setup input: " + entry.getKey());
                    raw = stream.readNBytes(expected.bytes() + 1);
                }
                if (raw.length != expected.bytes() || !hash(raw).equals(expected.sha256())) throw new IOException("Changed packaged setup input: " + entry.getKey());
                payload.put(entry.getKey(), raw);
            }
            Files.createDirectory(target);
            for (var entry : payload.entrySet()) Files.write(target.resolve(entry.getKey()), entry.getValue(), StandardOpenOption.CREATE_NEW);
            Files.writeString(target.resolve("WARNINGS.md"), "# Exact nf-core container setup prerequisite\n\n" + ACTION + "\n", StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
            StringBuilder marker = new StringBuilder("{\"status\":\"COMPLETE_EXACT_NFCORE_CONTAINER_SETUP_EXPORT\",\"files\":{");
            boolean first = true;
            for (var entry : payload.entrySet()) {
                if (!first) marker.append(','); first = false;
                marker.append('"').append(entry.getKey()).append("\":{\"bytes\":").append(entry.getValue().length)
                    .append(",\"sha256\":\"").append(hash(entry.getValue())).append("\"}");
            }
            marker.append("},\"runtime_installed\":false,\"scientific_analysis_executed\":false,\"new_catalog_family_credit\":0}\n");
            Files.writeString(target.resolve("EXPORT-COMPLETED.json"), marker, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
            out.println("Exported complete exact nf-core container setup kit: " + target);
            out.println(ACTION); return 0;
        } catch (Exception failure) {
            err.println("FAIL2: setup export failed: " + failure.getMessage()); err.println(ACTION); return 2;
        }
    }

    private static String hash(byte[] raw) throws IOException {
        try { return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(raw)); }
        catch (NoSuchAlgorithmException impossible) { throw new IOException("Required SHA-256 unavailable", impossible); }
    }
}
