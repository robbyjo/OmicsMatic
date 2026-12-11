/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

/** Runs the pinned original MendelVar gene-overlap module on prepared intervals. */
final class MendelVarUpstream {
    private static final String ORIGINAL_HASH = "1edd23fe19ccf53cdb1568bf47162db24aa1ccac3d1fe745b26f2d97afb78772";
    private static final String RESOURCE = "/org/jlinalg/mendelvar/";
    private static final String HELP = """
        mendelvar original-overlap --intervals FILE --reference DIR --assembly GRCh37|GRCh38 --out NEW_DIR
          [--python PYTHON] [--bin-dir DIR] [--gene-upstream BASES] [--gene-downstream BASES]
        Supply a four-column headerless interval TSV (chromosome with chr prefix, start, end, ID)
        and a prepared MendelVar genome, disease and ontology reference tree for that assembly.
        Install Python with pandas, GIGGLE, bgzip, GNU sort and cat on Linux. The output
        disease_overlap.txt contains the original annotations; keep licensed rows private.
        """;

    private MendelVarUpstream() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (raw.length == 1 || (raw.length == 2 && raw[1].equals("--help"))) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(raw, 1, raw.length),
                Set.of("intervals", "reference", "assembly", "out", "python", "bin-dir", "gene-upstream", "gene-downstream"));
            Path intervals = Path.of(FollowupSupport.required(options, "intervals")).toAbsolutePath().normalize();
            Path reference = Path.of(FollowupSupport.required(options, "reference")).toAbsolutePath().normalize();
            String assembly = FollowupSupport.required(options, "assembly");
            if (!Set.of("GRCh37", "GRCh38").contains(assembly))
                throw new IllegalArgumentException("Use --assembly GRCh37 or GRCh38.");
            int upstream = FollowupSupport.integer(options, "gene-upstream", 0, 0, 20000);
            int downstream = FollowupSupport.integer(options, "gene-downstream", 0, 0, 20000);
            String python = FollowupSupport.executable(options.getOrDefault("python", "python3"));
            int[] status = {2};
            FollowupSupport.externalTransaction(options, "mendelvar-original-overlap", (dir, manifest) -> {
                manifest.put("upstream_revision", "3b06b9f957d319f6cf4cfdc8de13a505951e0de2");
                manifest.put("original_module_sha256", ORIGINAL_HASH);
                Path work = Files.createDirectory(dir.resolve("work"));
                String action = "";
                try {
                    if (!Files.isRegularFile(intervals) || !Files.isDirectory(reference)) {
                        status[0] = 3;
                        action = "Supply the prepared interval TSV and a readable MendelVar reference directory.";
                    } else {
                        String genome = assembly.equals("GRCh37") ? "gencode.v19" : "gencode.v31";
                        List<String> refs = List.of("genome/" + genome + ".annotation_filtered_transcript_appris_final.txt",
                            "disease/g_d_integrated_basic_desc_added2_hpo_removed.txt", "ontology/hgnc_complete_set.txt");
                        Map<String,String> hashes = new LinkedHashMap<>();
                        for (String ref : refs) {
                            Path file = reference.resolve(ref);
                            if (Files.isRegularFile(file))
                                hashes.put(ref, FollowupSupport.hash(file));
                        }
                        manifest.put("reference_sha256", hashes);
                        Files.copy(intervals, work.resolve("query.bed"));
                        manifest.put("intervals_sha256", FollowupSupport.hash(work.resolve("query.bed")));
                        for (String name : List.of("find_gene_overlaps.py", "run_original.py")) {
                            try (InputStream resource = MendelVarUpstream.class.getResourceAsStream(RESOURCE + name)) {
                                if (resource == null) throw new IOException("Missing packaged MendelVar resource " + name);
                                Files.copy(resource, work.resolve(name));
                            }
                        }
                        if (!FollowupSupport.hash(work.resolve("find_gene_overlaps.py")).equals(ORIGINAL_HASH))
                            throw new IOException("Unexpected packaged MendelVar source digest. Restore the verified tool JAR.");
                        manifest.put("driver_sha256", FollowupSupport.hash(work.resolve("run_original.py")));
                        ProcessBuilder pb = new ProcessBuilder(python, "-B", "run_original.py", assembly,
                            reference.toString(), Integer.toString(upstream), Integer.toString(downstream));
                        pb.directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("original.log").toFile());
                        if (options.containsKey("bin-dir")) {
                            Path binaries = Path.of(options.get("bin-dir")).toAbsolutePath().normalize();
                            pb.environment().put("PATH", binaries + java.io.File.pathSeparator + pb.environment().getOrDefault("PATH", ""));
                        }
                        Process process = null;
                        try {
                            process = pb.start();
                        } catch (IOException missingPython) {
                            status[0] = 3;
                            action = "Install Python with pandas or supply a runnable --python path. " + missingPython.getMessage();
                        }
                        if (process != null) {
                            try {
                                int code = process.waitFor();
                                manifest.put("original_exit_code", code);
                                status[0] = code == 0 ? 0 : (code == 3 ? 3 : 2);
                            } catch (InterruptedException interrupted) {
                                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                                process.destroyForcibly();
                                Thread.currentThread().interrupt();
                                throw interrupted;
                            }
                            if (Files.isRegularFile(work.resolve("upstream.log")))
                                Files.move(work.resolve("upstream.log"), dir.resolve("upstream.log"));
                            if (status[0] == 0)
                                Files.move(work.resolve("disease_overlap.txt"), dir.resolve("disease_overlap.txt"));
                            else
                                action = status[0] == 3
                                    ? "Inspect original.log, install the named runtime dependencies or supply the named reference file, then use a fresh output directory."
                                    : "Inspect original.log and upstream.log. Check input coordinates, assembly, annotation files and reported upstream errors before retrying.";
                            Path log = dir.resolve("upstream.log");
                            if (status[0] == 2 && Files.isRegularFile(log)) {
                                try (var lines = Files.lines(log)) {
                                    String diagnostic = lines.filter(line -> line.startsWith("!!ERROR:"))
                                        .reduce((first, last) -> last).orElse("");
                                    if (!diagnostic.isEmpty()) action = diagnostic + " " + action;
                                }
                            }
                        }
                    }
                } finally {
                    FollowupSupport.removeTree(work);
                }
                String state = status[0] == 0 ? "completed" : (status[0] == 3 ? "skipped" : "failed");
                manifest.put("analysis_status", state);
                Files.writeString(dir.resolve("status.tsv"), "analysis\tstatus\texit_code\noriginal-overlap\t" + state + "\t" + status[0] + "\n");
                if (status[0] != 0) {
                    String notice = (status[0] == 3 ? "SKIP3. " : "FAIL2. ") + action;
                    Files.writeString(dir.resolve("WARNINGS.md"), "# Original MendelVar analysis " + state + "\n\n" + notice + "\n");
                    err.println(notice);
                }
            });
            if (status[0] == 0) out.println("Original MendelVar disease_overlap.txt written.");
            return status[0];
        } catch (Exception error) {
            err.println("FAIL2. " + error.getMessage());
            return 2;
        }
    }
}
