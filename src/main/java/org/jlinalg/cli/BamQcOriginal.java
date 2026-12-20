/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

import static org.jlinalg.cli.FollowupSupport.*;

/** Trusted local installation of DecodeGenetics/BamQC v1.0.0. No shell or raw read logs. */
final class BamQcOriginal {
    private BamQcOriginal() {}
    private static final String SCRIPT = "73cfb7b6087ec187634616b4c46718739bf538867c60e66517a10faada4471e3";

    static List<BamQcCounts.Lane> execute(Map<String,String> opts, Path dir, Path bam, List<String> chroms,
                                          Map<String,Object> manifest, List<String> warnings) throws Exception {
        int timeout = integer(opts,"timeout-seconds",3600,1,604800);
        var paths = new LinkedHashMap<String,Path>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : List.of("reference","bamqualcheck","summary-script","python")) {
            Path file = BamQcCli.need(opts,key,key.equals("bamqualcheck") || key.equals("python"));
            paths.put(key,file);
            hashes.put(key,hash(file));
        }
        manifest.put("runtime_and_reference_sha256", hashes);
        manifest.put("seed",1);
        manifest.put("insert_size",1000);
        if (!SCRIPT.equals(hashes.get("summary-script")))
            throw new IOException("Use the unmodified v1.0.0 bamqc_summary.py with original LF line endings");
        String python = paths.get("python").toString();
        Path reference = paths.get("reference");
        Path scratch = Files.createDirectory(dir.resolve("work"));
        if (invoke(List.of(python,"-I","-B","-c","from scipy.optimize import brentq"),
                scratch, null, timeout) != 0)
            throw new BamQcCli.Missing("Install SciPy in the Python 3 environment named by --python");
        var lanes = BamQcCounts.count(bam,chroms,warnings,reference);
        if (lanes.isEmpty() || lanes.stream().anyMatch(l -> l.counts().get("total_read_pairs") == 0))
            throw new IOException("Use paired reads in every declared read group before summarizing");
        Path report = scratch.resolve("report.bamqc");
        int rc = invoke(List.of(paths.get("bamqualcheck").toString(),"-r",reference.toString(),
                "-c",String.join(",",chroms),"-s","1","-i","1000","-o",report.toString(),bam.toString()),
                scratch,null,timeout);
        if (rc != 0 || !Files.isRegularFile(report,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("bamqualcheck failed (exit " + rc + "). Check BAM, AS tags, FASTA and memory");
        compare(report,lanes);
        Path summary = scratch.resolve("summary.tsv");
        rc = invoke(List.of(python,"-I","-B",paths.get("summary-script").toString(),"-t",report.toString()),
                scratch,summary,timeout);
        if (rc != 0 || Files.size(summary)==0)
            throw new IOException("bamqc_summary.py failed (exit " + rc
                    + "). Check lane coverage, histograms and SciPy");
        for (var e : paths.entrySet())
            if (!hashes.get(e.getKey()).equals(hash(e.getValue())))
                throw new IOException("File changed during run. Restore --" + e.getKey());
        Files.move(report, dir.resolve("report.bamqc"));
        Files.move(summary, dir.resolve("summary.tsv"));
        removeTree(scratch);
        return lanes;
    }

    // The C++ reporter emits 13 scalar lines per RG followed by histograms.
    static void compare(Path report, List<BamQcCounts.Lane> lanes) throws IOException {
        var expected = new HashMap<List<String>,Map<String,Long>>();
        for (var lane : lanes) expected.put(List.of(lane.sample(),lane.lane()), lane.counts());
        try (var reader = Files.newBufferedReader(report)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (!line.startsWith("sample_id ")) continue;
                String group = reader.readLine();
                if (group == null || !group.startsWith("lane ")) throw new IOException("Missing BamQC lane");
                var counts = expected.remove(List.of(line.substring(10), group.substring(5)));
                if (counts == null) throw new IOException("Unexpected or duplicate BamQC read group");
                var remaining = new HashMap<>(counts);
                for (int i=0; i<counts.size(); i++) {
                    String next = reader.readLine();
                    int space = next == null ? -1 : next.indexOf(' ');
                    if (space < 1) throw new IOException("Truncated BamQC counters");
                    Long value = remaining.remove(next.substring(0,space));
                    if (value == null || !next.substring(space+1).equals(value.toString()))
                        throw new IOException("BamQC counters disagree with Java. Check read groups and build version");
                }
            }
        }
        if (!expected.isEmpty()) throw new IOException("Missing BamQC read group. Check the input and runtime");
    }

    private static int invoke(List<String> command, Path scratch, Path stdout, int timeout) throws Exception {
        ProcessBuilder builder = new ProcessBuilder(command).directory(scratch.toFile());
        builder.environment().put("OPENBLAS_NUM_THREADS","1");
        builder.environment().put("OMP_NUM_THREADS","1");
        builder.redirectOutput(stdout == null ? ProcessBuilder.Redirect.DISCARD : ProcessBuilder.Redirect.to(stdout.toFile()));
        // A parser error can contain read names and bases. Inspect diagnostics privately.
        builder.redirectError(ProcessBuilder.Redirect.DISCARD);
        Process process;
        try {
            process = builder.start();
        } catch (IOException e) {
            throw new BamQcCli.Missing("Check the executable, its libraries and permission to launch "
                    + Path.of(command.get(0)).getFileName());
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("Process timed out. Check data sizes and increase --timeout-seconds");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }
}
