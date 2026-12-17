/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

import static java.nio.file.LinkOption.NOFOLLOW_LINKS;

/** Run the v0.6 plotting script on the normalized, already validated points.tsv only. */
final class StainedGlassOriginal {
    private StainedGlassOriginal() {}

    private static final String SHA256 = "b5f9aba274dd7a658663c6ad4d92ae5471b276410cd114c8c1c092acf7a2af3e";
    private static final String SCRIPT = "Supply --script with the unmodified StainedGlass v0.6 workflow/scripts/aln_plot.R.";
    private static final String RUNTIME = "Install R and supply --rscript with its absolute Rscript path, or put Rscript on PATH.";
    private static final String PACKAGES = "Install missing R packages, check R_LIBS_USER and set PYTHON to the full path of a Python 3 interpreter with argparse and json.";
    private static final String PROBE = """
            deps <- c('ggplot2','dplyr','scales','RColorBrewer','data.table','cowplot','glue','parallel','argparse','findpython')
            missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly=TRUE)]
            if (!('findpython' %in% missing)) {
                python <- tryCatch(findpython::find_python_cmd(required_modules=c('argparse','json')), error=function(e) '')
                if (!length(python) || !nzchar(python[1])) missing <- c(missing, 'Python 3 for argparse')
            }
            if (length(missing)) {
                cat('Missing or unloadable dependencies', paste(missing, collapse=', '), '\\n')
                quit(status=3)
            }
            cat('R', as.character(getRversion()), '\\n')
            for (dep in deps) cat(dep, as.character(packageVersion(dep)), '\\n')
            """;

    static void plot(Path staging, Map<String,String> options, Map<String,Object> manifest,
                     List<String> warnings, List<String> names) throws IOException {
        String source = options.get("script");
        if (source == null || source.isBlank() || !Files.isRegularFile(Path.of(source), NOFOLLOW_LINKS)
                || !Files.isReadable(Path.of(source))) {
            throw new VariantScoreAnalysis.Unavailable(SCRIPT);
        }
        Path original = Path.of(source);
        if (!SHA256.equals(FollowupSupport.hash(original))) throw new IOException("Script SHA-256 mismatch. " + SCRIPT);
        Path executable = runtime(options.get("rscript"));
        Path points = staging.resolve("points.tsv");
        if (!Files.isRegularFile(points, NOFOLLOW_LINKS)) throw new IOException("Missing normalized points.tsv");
        String inputDigest = FollowupSupport.hash(points);
        Set<String> figures = expected(names);
        Path script = staging.resolve("aln_plot.R");
        Path probe = staging.resolve("check-runtime.R");
        Path log = Files.createTempFile(staging, "stainedglass-", ".log");
        try {
            // Pin the private copy used by the child, independent of changes to the supplied path.
            Files.copy(original, script, NOFOLLOW_LINKS);
            if (!Files.isRegularFile(script, NOFOLLOW_LINKS) || !SHA256.equals(FollowupSupport.hash(script)))
                throw new IOException("Staged script SHA-256 mismatch. " + SCRIPT);
            manifest.put("plot_script_sha256", SHA256);
            manifest.put("plot_rscript", executable.toString());
            // Rscript on Windows can silently truncate a multiline -e expression.
            Files.writeString(probe, PROBE, StandardOpenOption.CREATE_NEW);
            String versions = run(staging, log, List.of(executable.toString(), "--vanilla", "check-runtime.R"), true);
            if (versions.lines().noneMatch(line -> line.startsWith("R ")) ||
                    versions.lines().noneMatch(line -> line.startsWith("ggplot2 ")))
                throw new IOException("Incomplete R dependency report. " + PACKAGES);
            manifest.put("plot_runtime", versions.strip().lines().map(String::strip).toList());
            Files.createDirectory(staging.resolve("results"));
            String output = run(staging, log, List.of(executable.toString(), "--vanilla", "aln_plot.R",
                    "--bed", "points.tsv", "--threads", "1", "--prefix", "plot"), false);
            if (!SHA256.equals(FollowupSupport.hash(script)) || !SHA256.equals(FollowupSupport.hash(original))
                    || !Files.isRegularFile(points, NOFOLLOW_LINKS) || !inputDigest.equals(FollowupSupport.hash(points)))
                throw new IOException("Plot script or normalized input changed during execution.");
            reportWarnings(output, warnings);
        } finally {
            Files.deleteIfExists(probe);
            Files.deleteIfExists(log);
            Files.deleteIfExists(script);
        }

        // Some R graphics devices create a default plot when laying out the insets.
        Path device = staging.resolve("Rplots.pdf");
        if (Files.isRegularFile(device, NOFOLLOW_LINKS)) {
            verifyFigure(device, false);
            Files.delete(device);
        }
        validate(staging, figures);
        manifest.put("original_plot_files", figures.size());
    }

    private static Path runtime(String configured) throws IOException {
        if (configured != null) {
            Path candidate = Path.of(configured);
            if (!candidate.isAbsolute()) throw new IOException("--rscript requires an absolute executable path.");
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toRealPath();
        } else {
            String name = File.separatorChar == '\\' ? "Rscript.exe" : "Rscript";
            for (String directory : System.getenv().getOrDefault("PATH", "").split(File.pathSeparator)) {
                if (directory.isBlank()) continue;
                Path candidate = Path.of(directory).resolve(name);
                if (candidate.isAbsolute() && Files.isRegularFile(candidate) && Files.isExecutable(candidate))
                    return candidate.toRealPath();
            }
        }
        throw new VariantScoreAnalysis.Unavailable(RUNTIME);
    }

    private static String run(Path staging, Path log, List<String> command, boolean probe) throws IOException {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(staging.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Could not start Rscript. " + RUNTIME);
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(probe ? 120 : 1800, TimeUnit.SECONDS))
                throw new IOException("Rscript timed out. Check available memory and retry with fewer panels.");
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IOException("StainedGlass plotting interrupted.", e);
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        String tail;
        try (var file = new RandomAccessFile(log.toFile(), "r")) {
            byte[] bytes = new byte[(int) Math.min(8192, file.length())];
            file.seek(file.length() - bytes.length);
            file.readFully(bytes);
            tail = new String(bytes, StandardCharsets.UTF_8).strip();
        }
        if (process.exitValue() != 0) {
            String detail = tail.replaceAll("\\s+", " ");
            if ((probe && process.exitValue() == 3) || detail.contains("there is no package called")
                    || detail.contains("package or namespace load failed") || detail.contains("Couldn't find a sufficient Python"))
                throw new VariantScoreAnalysis.Unavailable(detail + ". " + PACKAGES);
            throw new IOException("StainedGlass Rscript failed (exit " + process.exitValue()
                    + "). Check the R setup and plotting data. " + detail);
        }
        return tail;
    }

    private static void reportWarnings(String log, List<String> warnings) {
        if (!log.toLowerCase(Locale.ROOT).contains("warning")) return;
        warnings.add("WARNING. R issued plotting or package warnings. Boundary tiles outside the axes may be omitted. "
                + "Check points.tsv and the R package versions in manifest.yaml.");
        log.lines().map(String::strip)
                .map(line -> line.replaceFirst("^[0-9]+: ", ""))
                .filter(line -> line.startsWith("Removed ") || line.startsWith("There were ")
                        || line.contains("was built under R version"))
                .distinct().limit(16).forEach(warnings::add);
    }

    private static Set<String> expected(List<String> names) throws IOException {
        var unique = new TreeSet<String>(String.CASE_INSENSITIVE_ORDER);
        for (String name : names) {
            if (!name.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") || name.endsWith(".") || !unique.add(name))
                throw new IOException("Use distinct, path-safe names for the original plots.");
        }
        Set<String> files = new LinkedHashSet<>();
        for (String ext : List.of("pdf", "png")) {
            String root = "results/plot_figures/" + ext + "s/plot";
            files.add(root + ".facet.all." + ext);
            for (String tri : List.of("TRUE", "FALSE")) {
                for (String shared : List.of("TRUE", "FALSE"))
                    files.add(root + ".tri." + tri + "__onecolorscale." + shared + "__all." + ext);
                for (String name : names)
                    files.add("results/plot_figures/" + ext + "s/" + name + "/plot__" + name + "__tri." + tri + "." + ext);
            }
        }
        return files;
    }

    private static void validate(Path staging, Set<String> figures) throws IOException {
        Set<String> pending = new LinkedHashSet<>(figures);
        Set<String> directories = new HashSet<>();
        for (String file : figures) {
            for (int i = file.indexOf('/'); i >= 0; i = file.indexOf('/', i + 1))
                directories.add(file.substring(0, i));
        }
        try (var paths = Files.walk(staging)) {
            var iterator = paths.iterator();
            while (iterator.hasNext()) {
                Path entry = iterator.next();
                if (entry.equals(staging)) continue;
                String name = staging.relativize(entry).toString().replace(File.separatorChar, '/');
                if (Files.isDirectory(entry, NOFOLLOW_LINKS) && directories.contains(name)) continue;
                if (!Files.isRegularFile(entry, NOFOLLOW_LINKS))
                    throw new IOException("Unexpected directory, link or non-file in StainedGlass output " + name);
                if (name.equals("points.tsv")) continue;
                if (!pending.remove(name)) throw new IOException("Unexpected StainedGlass output " + name);
                verifyFigure(entry, name.endsWith(".png"));
            }
        }
        if (!pending.isEmpty()) throw new IOException("Missing StainedGlass plot " + pending.iterator().next()
                + ". Check the R setup, label spelling and self comparisons.");
    }

    private static void verifyFigure(Path file, boolean png) throws IOException {
        byte[] signature = png ? HexFormat.of().parseHex("89504e470d0a1a0a0000000d49484452")
                : "%PDF-".getBytes(StandardCharsets.US_ASCII);
        try (var input = new RandomAccessFile(file.toFile(), "r")) {
            boolean valid = input.length() >= 32;
            if (valid) {
                byte[] first = new byte[signature.length];
                input.readFully(first);
                valid = Arrays.equals(first, signature);
                if (png) {
                    valid &= input.readInt() > 0 && input.readInt() > 0;
                    input.seek(input.length() - 12);
                    valid &= input.readInt() == 0 && input.readLong() == 0x49454e44ae426082L;
                } else {
                    input.seek(input.length() - 32);
                    byte[] end = new byte[32];
                    input.readFully(end);
                    valid &= new String(end, StandardCharsets.US_ASCII).stripTrailing().endsWith("%%EOF");
                }
            }
            if (!valid) throw new IOException("Invalid or truncated StainedGlass figure " + file.getFileName());
        }
    }
}
