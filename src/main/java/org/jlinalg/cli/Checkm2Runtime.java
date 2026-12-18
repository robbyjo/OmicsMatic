/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.hash;

/** Original 1.0.2 quality estimation, restricted to the default nucleotide profile. */
final class Checkm2Runtime {
    private Checkm2Runtime() {}

    static final String LOCK = "3ec2964019fc1072f8a5047fa2ad34d2cf050e2108211dbc9b75e63881412a1d";
    static final String DATABASE = "aff3badcd2bd389539e833b5a0d446c13fb257d71abcb6c73fac38e8ab070acb";
    static final String MODULE = "lib/python3.8/site-packages/checkm2/";
    static final Map<String,String> MODELS = Map.of(
            "general_model_COMP.gbm", "f335f1d8c3587aa2abe91ad39ba2a60854901ab5d561d6a46878b68a8598023f",
            "specific_model_COMP.hd5", "00744545f7d8c6f17335590ac06ac497c563bfe7cbec960f3893e787231f3fbe",
            "model_CONT.gbm", "d3ab26b7a8c20a942aa9ef3c8f4b5d77eb985a704526aef3aacb63f8f7764bda");
    private static final Pattern FASTA = Pattern.compile("([a-zA-Z0-9_][a-zA-Z0-9_.-]*)\\.(?:fa|fasta|fna)(?:\\.gz)?");

    static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    static Path readable(Path input) throws IOException {
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new NoSuchFileException("Supply a readable file " + input);
        return input;
    }

    static void safe(Path path) throws IOException {
        require(path.toString().matches("/[A-Za-z0-9_./-]+"),
                "Use absolute Linux paths without spaces or shell metacharacters for runtime, database and output");
    }

    static String verify(Path prefix) throws IOException {
        Path lock = readable(prefix.resolve("linux-64.lock"));
        safe(prefix);
        require(hash(lock).equals(LOCK), "CheckM2 package lock mismatch. Reinstall with checkm2/install.py");
        var hashes = new HashSet<String>();
        for (String line : Files.readAllLines(lock))
            if (line.contains("#")) hashes.add(line.substring(line.indexOf('#') + 1));
        try (var files = Files.newDirectoryStream(prefix.resolve("conda-meta"), "*.json")) {
            for (Path f : files) {
                var metadata = ScviRecipeJson.parse(Files.readString(f));
                require(metadata instanceof Map<?,?> m && hashes.remove(m.get("sha256")),
                        "Unexpected package. Restore the locked environment");
            }
        }
        require(hashes.isEmpty(), "Missing packages. Restore the locked CheckM2 environment");
        Path index = readable(prefix.resolve("checkm2.sha256"));
        var listed = new HashSet<String>();
        var root = prefix.toRealPath();
        for (String line : Files.readAllLines(index)) {
            String[] fields = line.split(" ", 2);
            require(fields.length == 2 && fields[0].matches("[a-f0-9]{64}") && listed.add(fields[1]),
                    "Invalid CheckM2 file inventory");
            Path file = prefix.resolve(fields[1]).normalize();
            require(file.startsWith(prefix) && readable(file).toRealPath().startsWith(root)
                            && hash(file).equals(fields[0]), "CheckM2 runtime file changed " + fields[1]);
        }
        for (String bin : List.of("bin/checkm2", "bin/diamond", "bin/prodigal", "bin/python")) {
            require(listed.contains(bin), "Missing executable identity " + bin);
            if (!Files.isExecutable(prefix.resolve(bin))) throw new AccessDeniedException("Check permissions for " + bin);
        }
        for (var model : MODELS.entrySet()) {
            String path = MODULE + "models/" + model.getKey();
            require(listed.contains(path) && hash(prefix.resolve(path)).equals(model.getValue()),
                    "Wrong CheckM2 1.0.2 model " + model.getKey());
        }
        for (String path : List.of("models/scaler.sav", "models/cosine_table.pkl", "predictQuality.py",
                "version/version_hashes_1.0.2.json", "data/feature_ordering.json"))
            require(listed.contains(MODULE + path), "Missing runtime identity " + path);
        return hash(index);
    }

    record Size(long bases, long contigs, long longest, long n50) {}

    // prodigal.py takes the median over length-weighted contigs, averaging the middle pair.
    static Size size(Collection<Long> contigs) throws IOException {
        require(!contigs.isEmpty(), "Empty assembly");
        long total = 0;
        long[] lengths = contigs.stream().mapToLong(Long::longValue).sorted().toArray();
        for (long len : lengths) total = Math.addExact(total, len);
        long left = (total - 1) / 2, right = total / 2, consumed = 0, lower = 0;
        for (long len : lengths) {
            consumed += len;
            if (lower == 0 && consumed > left) lower = len;
            if (consumed > right)
                return new Size(total, lengths.length, lengths[lengths.length-1], lower + (len - lower) / 2);
        }
        throw new IOException("Invalid assembly length");
    }

    static Map<String,Path> inputs(Path source) throws IOException {
        if (!Files.isDirectory(source) || !Files.isReadable(source))
            throw new NoSuchFileException("Supply a directory of assemblies " + source);
        var files = new TreeMap<String,Path>();
        try (var list = Files.list(source)) {
            for (Path p : list.toList()) {
                var match = FASTA.matcher(p.getFileName().toString());
                require(match.matches() && !Files.isSymbolicLink(p), "Use a dedicated input directory with "
                        + "simple, distinct *.fa, *.fna or *.fasta names, optionally .gz. Check " + p.getFileName());
                require(files.putIfAbsent(match.group(1), readable(p)) == null,
                        "Duplicate assembly name " + match.group(1));
            }
        }
        require(!files.isEmpty(), "Supply at least one assembly");
        return files;
    }

    static void validate(List<Checkm2Reports.Row> rows, Map<String,Size> sizes, String log) throws IOException {
        require(Pattern.compile("Running CheckM2 version 1[.]0[.]2(?:\\s|$)").matcher(log).find() && log.contains("CheckM2 finished successfully.")
                        && !Pattern.compile("(?im)\\[(error|critical)\\]|(?:ERROR|CRITICAL):|traceback \\(most recent call last\\)").matcher(log).find(),
                "CheckM2 did not confirm a clean 1.0.2 run. Inspect checkm2.log");
        var remaining = new HashMap<>(sizes);
        for (var row : rows) {
            var size = remaining.remove(row.name());
            require(new Size(row.genomeSize(),row.contigs(),row.maxContig(),row.n50()).equals(size),
                    "Unexpected assembly ID or assembly statistics for " + row.name());
            require(row.translationTable() == 4 || row.translationTable() == 11, "Unexpected translation table");
        }
        require(remaining.isEmpty(), "Missing CheckM2 report rows for " + remaining.keySet());
    }

    private static void execute(Path prefix, Path db, Path stage, int seconds)
            throws IOException, InterruptedException {
        // Python 3.8 uses a filesystem socket under TMPDIR for multiprocessing.Manager.
        // The absolute output path plus its socket suffix can exceed Linux's 108-byte limit.
        Path temp = Files.createTempDirectory(Path.of("/tmp"), "cm2-",
                java.nio.file.attribute.PosixFilePermissions.asFileAttribute(
                        java.nio.file.attribute.PosixFilePermissions.fromString("rwx------")));
        try {
            call(prefix, db, stage, seconds, temp);
        } finally {
            FollowupSupport.removeTree(temp);
        }
    }

    private static void call(Path prefix, Path db, Path stage, int seconds, Path temp)
            throws IOException, InterruptedException {
        var process = new ProcessBuilder(prefix.resolve("bin/checkm2").toString(), "predict", "--threads", "1",
                "--input", "assemblies", "-x", "fna", "--output-directory", "original",
                "--database_path", db.toString(), "--remove_intermediates")
                .directory(stage.toFile()).redirectErrorStream(true)
                .redirectOutput(stage.resolve("checkm2.log").toFile());
        var env = process.environment();
        env.clear();
        env.put("PATH", prefix.resolve("bin") + ":/usr/bin:/bin");
        env.put("LC_ALL", "C");
        env.put("PYTHONDONTWRITEBYTECODE", "1");
        env.put("TMPDIR", temp.toString());
        env.put("HOME", Files.createDirectory(stage.resolve("home")).toString());
        for (String key : List.of("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS"))
            env.put(key, "1");
        Process p;
        try {
            p = process.start();
        } catch (IOException ex) {
            throw new AccessDeniedException("Cannot start CheckM2. Check the pinned runtime and execution permissions");
        }
        try {
            p.getOutputStream().close();
            require(p.waitFor(seconds, TimeUnit.SECONDS),
                    "CheckM2 timeout. Inspect checkm2.log and increase --timeout-seconds if appropriate");
            require(p.exitValue() == 0, "CheckM2 exited with code " + p.exitValue() + ". Inspect checkm2.log");
        } finally {
            if (p.isAlive()) {
                var children = p.descendants().toList();
                p.destroyForcibly();
                children.forEach(ProcessHandle::destroyForcibly);
                p.waitFor();
            }
        }
    }

    static List<Checkm2Reports.Row> predict(Path prefix, Path db, Path source, Path stage, int seconds,
                                           Map<String,Object> meta, List<String> warnings)
            throws IOException, InterruptedException {
        String profile = verify(prefix);
        safe(stage);
        safe(readable(db));
        require(Files.size(db) == 3082500605L && DATABASE.equals(hash(db)),
                "Supply CheckM2 database version 2 from Zenodo 5571251. Check the uncompressed file SHA-256");
        meta.put("database_sha256", DATABASE);
        meta.put("package_lock_sha256", LOCK);
        meta.put("runtime_file_index_sha256", profile);
        meta.put("model_sha256", MODELS);
        var assemblies = inputs(source);
        Path folder = Files.createDirectory(stage.resolve("assemblies"));
        var inputHashes = new TreeMap<String,String>();
        var stagedHashes = new TreeMap<String,String>();
        var sizes = new TreeMap<String,Size>();
        for (var entry : assemblies.entrySet()) {
            String name = entry.getKey();
            Path fasta = folder.resolve(name + ".fna");
            inputHashes.put(name, hash(entry.getValue()));
            var lengths = AssemblyFasta.genome(entry.getValue(), fasta);
            sizes.put(name, size(lengths.values()));
            stagedHashes.put(name, hash(fasta));
        }
        meta.put("assembly_input_sha256", inputHashes);
        meta.put("assembly_fasta_sha256", stagedHashes);
        warnings.add("WARNING. CheckM2 1.0.2 scores may depend on batch composition. Keep the same "
                + "assemblies together for comparisons. Inspect the retained checkm2.log.");
        execute(prefix, db, stage, seconds);
        Path report = stage.resolve("original/quality_report.tsv");
        require(Files.isRegularFile(report), "Missing quality_report.tsv. Inspect checkm2.log");
        var rows = Checkm2Reports.parse(report, warnings);
        String log = Files.readString(stage.resolve("checkm2.log"));
        validate(rows, sizes, log);
        if (log.toLowerCase(Locale.ROOT).contains("warning"))
            warnings.add("WARNING. The upstream runtime emitted warnings. Read checkm2.log before using results.");
        require(assemblies.equals(inputs(source)), "Assembly file list changed during CheckM2 execution");
        for (var entry : assemblies.entrySet()) {
            String name = entry.getKey();
            require(inputHashes.get(name).equals(hash(entry.getValue()))
                    && stagedHashes.get(name).equals(hash(folder.resolve(name + ".fna"))),
                    "Assembly changed during execution " + name);
        }
        require(profile.equals(verify(prefix)) && DATABASE.equals(hash(db)),
                "Runtime or reference changed during CheckM2 execution");
        meta.put("quality_report_sha256", hash(report));
        Files.move(report, stage.resolve("quality_report.tsv"));
        return rows;
    }
}
