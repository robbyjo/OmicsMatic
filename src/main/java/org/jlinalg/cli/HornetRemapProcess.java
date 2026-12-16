/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run remapping pipeline stages without a shell, holding logs in the transaction. */
final class HornetRemapProcess {
    private HornetRemapProcess() {}
    static void run(List<List<String>> commands,Path cwd,Path logs,String name,int seconds)
            throws IOException,InterruptedException {
        var builders=new ArrayList<ProcessBuilder>();
        var errors=new ArrayList<Path>();
        Path stdout=logs.resolve(name+".stdout.log");
        for (int i=0;i<commands.size();i++) {
            Path stderr=logs.resolve(name+"-"+(i+1)+".stderr.log");
            errors.add(stderr);
            builders.add(new ProcessBuilder(commands.get(i)).directory(cwd.toFile()).redirectError(stderr.toFile()));
        }
        builders.get(builders.size()-1).redirectOutput(stdout.toFile());
        List<Process> jobs;
        try { jobs=ProcessBuilder.startPipeline(builders); }
        catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Could not start "+name+" ("+ex.getMessage()+"). Install the indicated executable and its dependencies, or supply its full path");
        }
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(seconds);
        try {
            for (Process job:jobs) {
                long remaining=deadline-System.nanoTime();
                if (!job.waitFor(Math.max(0L,remaining),TimeUnit.NANOSECONDS))
                    throw new IOException(name+" exceeded "+seconds+" seconds. Check the reference size and --timeout-seconds");
            }
            var failures=new ArrayList<String>();
            boolean missingDependency=false;
            for (int i=0;i<jobs.size();i++) {
                int status=jobs.get(i).exitValue();
                if (status==0) continue;
                String diagnostic=tail(errors.get(i));
                failures.add(commands.get(i).get(0)+" exited "+status+" during "+name+". "+diagnostic);
                missingDependency |= diagnostic.contains("error while loading shared libraries") ||
                        (status==127 && (diagnostic.contains("not found") || diagnostic.contains("No such file")));
            }
            if (!failures.isEmpty()) {
                String details=String.join("\n",failures);
                if (missingDependency) throw new VariantScoreAnalysis.Unavailable(details+". Restore the indicated runtime dependency");
                throw new IOException(details);
            }
        } finally {
            for (var job:jobs) if(job.isAlive()) {
                OwnedProcesses.descendants(job).forEach(ProcessHandle::destroyForcibly);
                job.destroyForcibly();
            }
        }
    }
    private static String tail(Path file) throws IOException {
        try (var f=new RandomAccessFile(file.toFile(),"r")) {
            int n=(int)Math.min(2500L,f.length());
            f.seek(f.length()-n);
            byte[] data=new byte[n]; f.readFully(data);
            return new String(data,StandardCharsets.UTF_8).strip();
        }
    }
    static String version(String tool,Path dir,String label,int timeout) throws Exception {
        run(List.of(List.of(tool,"--version")),dir,dir,label,Math.min(timeout,60));
        return new String(Files.readAllBytes(dir.resolve(label+".stdout.log")),StandardCharsets.UTF_8)
                .lines().findFirst().orElse("").strip();
    }
}
