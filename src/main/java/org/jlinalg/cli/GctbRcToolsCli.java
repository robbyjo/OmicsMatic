/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import static org.jlinalg.cli.GctbRcAudit.require;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original annotated low-rank SBayesRC with GCTB 2.5.5 default fit options. */
public final class GctbRcToolsCli {
    private GctbRcToolsCli() { }

    private static final String HELP = """
            GctbRcToolsCli --fit GCTB_2.5.5 MATCHED_EIGEN_DIR GWAS.ma ANNOTATIONS.tsv NEW_DIR
            GctbRcToolsCli --fit-weights GCTB_2.5.5 MATCHED_EIGEN_DIR GWAS.ma ANNOTATIONS.tsv NEW_DIR
            GctbRcToolsCli --verify SAVED_DIR
            GctbRcToolsCli --replay SAVED_DIR GCTB_2.5.5 NEW_DIR
            """;
    private static final String ACTION = """
            SKIP3 (exit 3): skip the analysis. Supply the permitted GCTB 2.5.5 Linux x86_64 executable and the required inputs.
            FAIL2 (exit 2): discard partial results. Read FAILURE.json, worker/stdout.log and worker/stderr.log.
            Correct the input, capacity or numerical cause and rerun into a fresh directory.
            Require COMPLETED.json and --verify before using worker/fit.snpRes. Check study-specific LD and allele orientation.
            """;
    private static final Pin BINARY = new Pin(5518608L, "649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346");
    private static final long MEMBER = 16L << 30, TOTAL = 128L << 30;
    private static final int MAX_FILES = 100_000;
    private static final String STATUS = "COMPLETE_GCTB255_DEFAULT_RC_MATCHED_EIGEN";
    private static final String WEIGHTS = "COMPLETE_GCTB255_RC_SNP_WEIGHTS_ONLY";

    public static void main(String[] args) {
        System.exit(run(args, System.out, System.err));
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        Path root = null;
        try {
            if (args.length == 1 && args[0].equals("--help")) {
                out.print(HELP + ACTION);
                return 0;
            }
            if (args.length == 2 && args[0].equals("--verify")) {
                boolean weightsOnly = verify(absolute(args[1]));
                out.println(weightsOnly ? "Verified the complete saved RC SNP weights." : "Verified the complete saved RC fit.");
                if (weightsOnly) out.print(Files.readString(absolute(args[1]).resolve("RESULT-SCOPE.txt")));
                return 0;
            }
            boolean replay = args.length == 4 && args[0].equals("--replay");
            boolean weightsOnly = args.length == 6 && args[0].equals("--fit-weights");
            require(replay || weightsOnly || (args.length == 6 && args[0].equals("--fit")), HELP);
            Path saved = replay ? absolute(args[1]) : null;
            Path executable = absolute(args[replay ? 2 : 1]);
            Path ld = replay ? saved.resolve("inputs/ld") : absolute(args[2]);
            Path gwas = replay ? saved.resolve("inputs/gwas.ma") : absolute(args[3]);
            Path annotation = replay ? saved.resolve("inputs/annotations.tsv") : absolute(args[4]);
            Path dest = absolute(args[args.length - 1]);
            directory(dest.getParent());
            require(!dest.startsWith(ld) && (saved == null || !dest.startsWith(saved)), "Place output outside input directories");
            if (replay) weightsOnly = verify(saved);
            if (dest.getFileSystem().supportedFileAttributeViews().contains("posix")) {
                Files.createDirectory(dest, PosixFilePermissions.asFileAttribute(PosixFilePermissions.fromString("rwx------")));
            } else {
                Files.createDirectory(dest);
            }
            root = dest;
            Files.writeString(root.resolve("WARNINGS.md"), ACTION, StandardOpenOption.CREATE_NEW);
            if (!System.getProperty("os.name").equals("Linux") || !List.of("amd64", "x86_64").contains(System.getProperty("os.arch"))) {
                throw new GctbWorkflowRuntime.Unavailable("GCTB 2.5.5 execution requires Linux x86_64. Saved verification is portable.");
            }
            if (!Files.isExecutable(executable) || !Files.isRegularFile(executable, LinkOption.NOFOLLOW_LINKS) ||
                    Files.size(executable) != BINARY.bytes() || !BINARY.equals(pin(executable, BINARY.bytes(), () -> {}))) {
                throw new GctbWorkflowRuntime.Unavailable("Supply the exact GCTB 2.5.5 Linux executable");
            }
            Path input = Files.createDirectory(root.resolve("inputs"));
            Files.createDirectory(input.resolve("ld"));
            copyRequired(gwas, input.resolve("gwas.ma"));
            copyRequired(annotation, input.resolve("annotations.tsv"));
            copyRequired(ld.resolve("snp.info"), input.resolve("ld/snp.info"));
            copyRequired(ld.resolve("ldm.info"), input.resolve("ld/ldm.info"));
            captureEigen(ld, input.resolve("ld"));
            GctbRcAudit.preflight(input);
            var inputs = inventory(input);
            writeJson(root.resolve("INPUTS.json"), inputs);
            Files.createDirectory(root.resolve("worker"));
            var argv = List.of(executable.toString(), "--gwas-summary", "../inputs/gwas.ma", "--ldm-eigen", "../inputs/ld",
                    "--sbayes", "RC", "--annot", "../inputs/annotations.tsv", "--out", "fit");
            var process = new LinkedHashMap<String, Object>();
            int exit;
            try {
                exit = GctbWorkflowRuntime.execute(argv, 1, root, GctbWorkflowRuntime.processLimits(MEMBER, TOTAL, MAX_FILES, 259200),
                        process, () -> {});
            } finally {
                writeJson(root.resolve("PROCESS.json"), process);
            }
            if (exit == 126 || exit == 127) throw new GctbWorkflowRuntime.Unavailable("Provider/loader unable to start, inspect worker/stderr.log");
            require(exit == 0, "Original GCTB exit " + exit);
            require(BINARY.equals(pin(executable, BINARY.bytes(), () -> {})) && inputs.equals(inventory(input)),
                    "Executable or captured inputs changed during fit");
            var result = validate(root, weightsOnly);
            if (weightsOnly) {
                String scope = scopeNotice(result);
                Files.writeString(root.resolve("RESULT-SCOPE.txt"), scope, StandardOpenOption.CREATE_NEW);
                Files.writeString(root.resolve("WARNINGS.md"), scope, StandardOpenOption.APPEND);
                out.print(scope);
            }
            if (replay) {
                var expected = science(saved);
                require(expected.equals(science(root)), "Fresh original scientific outputs differ");
                writeJson(root.resolve("REPLAY.json"), Map.of("exact_scientific_files", expected));
            }
            writeJson(root.resolve("COMPLETED.pending"), Map.of("profile", weightsOnly ? WEIGHTS : STATUS, "provider", BINARY,
                    "files", inventory(root), "audit", result));
            Files.move(root.resolve("COMPLETED.pending"), root.resolve("COMPLETED.json"), StandardCopyOption.ATOMIC_MOVE);
            out.println("Complete SBayesRC weights: " + root.resolve("worker/fit.snpRes"));
            return 0;
        } catch (Exception | OutOfMemoryError failure) {
            int code = failure instanceof GctbWorkflowRuntime.Unavailable || failure instanceof AccessDeniedException ? 3 : 2;
            String message = (code == 3 ? "SKIP3: " : "FAIL2: ") + failure;
            err.println(message + "\n" + ACTION);
            if (root != null) {
                try {
                    writeJson(root.resolve("FAILURE.json"), Map.of("exit", code, "error", message, "required_action", ACTION));
                } catch (IOException recordFailure) {
                    err.println("Could not write failure details: " + recordFailure);
                }
            }
            return code;
        }
    }

    private static Path absolute(String value) { return Path.of(value).toAbsolutePath().normalize(); }

    private static void copyRequired(Path source, Path dest) throws IOException {
        if (Files.notExists(source)) throw new GctbWorkflowRuntime.Unavailable("Missing input " + source);
        GctbWorkflowData.copy(source, dest, MEMBER);
    }

    private static void captureEigen(Path source, Path dest) throws IOException {
        var ids = new HashSet<Integer>();
        long nextIndex = 0;
        try (var rows = Files.newBufferedReader(dest.resolve("ldm.info"));
             var snps = Files.newBufferedReader(dest.resolve("snp.info"))) {
            GctbRcAudit.header(rows, "Block Chrom StartSnpIdx StartSnpID EndSnpIdx EndSnpID NumSnps");
            GctbRcAudit.header(snps, "Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block");
            for (String line; (line = rows.readLine()) != null;) {
                String[] block = GctbRcAudit.fields(line);
                require(block.length == 7, "Invalid LD block metadata");
                int id = Integer.parseInt(block[0]), count = Integer.parseInt(block[6]);
                require(id >= 0 && ids.add(id) && count > 0 && Long.parseLong(block[2]) == nextIndex &&
                        Long.parseLong(block[4]) == nextIndex + count - 1, "Incomplete/duplicate LD block partition");
                for (int i = 0; i < count; i++) {
                    String snp = snps.readLine();
                    require(snp != null, "Truncated LD SNP metadata");
                    String[] axis = GctbRcAudit.fields(snp);
                    require(axis.length == 10 && axis[0].equals(block[1]) && Long.parseLong(axis[2]) == nextIndex++ &&
                            Integer.parseInt(axis[9]) == id && (i != 0 || axis[1].equals(block[3])) &&
                            (i != count - 1 || axis[1].equals(block[5])), "LD SNP and block axes disagree");
                }
                String filename = "block" + id + ".eigen.bin";
                Path binary = dest.resolve(filename);
                copyRequired(source.resolve(filename), binary);
                try (var reader = new DataInputStream(new BufferedInputStream(Files.newInputStream(binary)))) {
                    require(Integer.reverseBytes(reader.readInt()) == count, "LD eigen SNP count mismatch");
                    int rank = Integer.reverseBytes(reader.readInt());
                    require(rank > 0 && rank <= count && Files.size(binary) == 16L + 4L * rank * (count + 1L),
                            "Invalid eigen rank or truncated eigen matrix");
                    long values = 2L + (count + 1L) * rank;
                    for (long i = 0; i < values; i++) {
                        float f = Float.intBitsToFloat(Integer.reverseBytes(reader.readInt()));
                        require(Float.isFinite(f) && (i >= rank + 2L || f > 0), "Invalid original eigen value/header");
                    }
                }
            }
            require(!ids.isEmpty() && snps.readLine() == null, "LD blocks must span the entire SNP axis");
        }
    }

    private static Map<String, Pin> inventory(Path path) throws IOException {
        Map<String, Pin> result = new TreeMap<>();
        for (var item : tree(path, MAX_FILES, TOTAL, MEMBER, () -> {}).entrySet()) {
            require(item.getValue().kind().equals("file"), "Linked files are unsupported");
            result.put(item.getKey(), item.getValue().pin());
        }
        return result;
    }

    private static Map<String, Pin> science(Path root) throws IOException {
        var result = inventory(root.resolve("worker"));
        result.remove("stdout.log");
        result.remove("stderr.log");
        return result;
    }

    private static String scopeNotice(Map<String,Object> audit) throws IOException {
        var cells = list(audit.get("undefined_annotation_sd"));
        return "SNP WEIGHTS ONLY. Use worker/fit.snpRes for the scored SNP estimates.\n" +
                (cells.isEmpty() ? "" : "WARNING: GCTB reported undefined annotation uncertainty. Exclude these estimates from inference:\n"
                        + String.join("\n", cells.stream().map(Object::toString).toList()) + "\n");
    }

    private static Map<String, Object> validate(Path root, boolean weightsOnly) throws IOException {
        Path worker = root.resolve("worker");
        String log = utf8(bytes(worker.resolve("stdout.log"), 64 << 20));
        require(Files.size(worker.resolve("stderr.log")) == 0 && !log.contains("Error:") && !log.contains("ERROR:") &&
                log.contains("GCTB 2.5.5") && log.contains("SBayesRC") && log.contains("MCMC cycles completed.") &&
                log.contains("Analysis finished:"), "Original RC fit failed or did not finish. Inspect both worker logs.");
        require(Files.size(worker.resolve("fit.skepticalSNPs")) == 0, "GCTB flagged SNPs. Review fit.skepticalSNPs before using any weights.");
        var result = GctbRcAudit.check(root, weightsOnly);
        require(log.contains(result.get("snps") + " matched SNPs in the annotation file") &&
                log.contains(result.get("snps") + " matched SNPs in the GWAS summary data"), "Incomplete GWAS/annotation match");
        return result;
    }

    static boolean verify(Path root) throws IOException {
        require(!Files.exists(root.resolve("FAILURE.json")), "Failed fit has no usable result");
        var saved = object(json(root.resolve("COMPLETED.json"), 64 << 20));
        var files = inventory(root);
        files.remove("COMPLETED.json");
        boolean weightsOnly = WEIGHTS.equals(saved.get("profile"));
        require((weightsOnly || STATUS.equals(saved.get("profile"))) && BINARY.equals(GctbWorkflowRuntime.fingerprint(saved.get("provider"))),
                "Unexpected RC provider/profile");
        GctbWorkflowRuntime.same(saved.get("files"), files, "Saved RC file inventory differs");
        var audit = validate(root, weightsOnly);
        GctbWorkflowRuntime.same(saved.get("audit"), audit, "Saved RC audit differs");
        if (weightsOnly) {
            require(Files.readString(root.resolve("RESULT-SCOPE.txt")).equals(scopeNotice(audit)) &&
                    Files.readString(root.resolve("WARNINGS.md")).endsWith(scopeNotice(audit)), "Missing SNP-weight scope warning");
        }
        return weightsOnly;
    }
}
