/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.FollowupSupport.*;

final class BwaMethOriginal {
    private BwaMethOriginal() {}
    static final String REF = "reference.fa";
    static final String CONVERTED = REF + ".bwameth.c2t";
    static final List<String> INDEX = List.of(REF,CONVERTED,CONVERTED+".amb",CONVERTED+".ann",
            CONVERTED+".bwt",CONVERTED+".pac",CONVERTED+".sa");

    record Runtime(Path script, Path bwa, Path samtools, String path, int timeout, Path log) {
        void execute(List<String> cmd, Path cwd, Path output) throws IOException, InterruptedException {
            var builder = new ProcessBuilder(cmd).directory(cwd.toFile())
                    .redirectError(ProcessBuilder.Redirect.appendTo(log.toFile()))
                    .redirectOutput(output == null ? ProcessBuilder.Redirect.appendTo(log.toFile())
                            : ProcessBuilder.Redirect.to(output.toFile()));
            builder.environment().put("PATH",path);
            Process proc;
            try {
                proc=builder.start();
            } catch (IOException e) {
                // POSIX execve reports ENOENT for an installed script with a missing shebang interpreter.
                if (Files.isRegularFile(Path.of(cmd.get(0))) && Files.isDirectory(cwd) && e.getCause()!=null
                        && e.getCause().getMessage()!=null && (e.getCause().getMessage().startsWith("error=2,")
                        || e.getCause().getMessage().matches("(?s)Exec failed, error: 2\\b.*")))
                    throw new NoSuchFileException("The installed " + cmd.get(0) + " could not start because its interpreter or executable loader is missing. Restore its runtime environment");
                throw e;
            }
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Process exceeded --timeout-seconds " + timeout);
                if (proc.exitValue()!=0) throw new IOException(Path.of(cmd.get(0)).getFileName() + " exited " + proc.exitValue());
            } finally {
                if (proc.isAlive()) {
                    OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                    proc.destroyForcibly();
                }
            }
        }
    }

    static Path executablePath(String name, String path) throws IOException {
        Path file = Path.of(name);
        if (file.isAbsolute() || file.getParent()!=null) {
            if (Files.isRegularFile(file) && Files.isExecutable(file)) return file.toAbsolutePath().normalize();
        } else for (String part : path.split(java.util.regex.Pattern.quote(File.pathSeparator))) {
            Path candidate = Path.of(part).resolve(name);
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toAbsolutePath().normalize();
        }
        throw new NoSuchFileException("Missing executable " + name + ". Configure --bwameth and make bwa and samtools available in its bin directory or PATH");
    }

    private static Runtime runtime(Map<String,String> opts,Path log) throws IOException {
        if (File.separatorChar != '/') throw new NoSuchFileException("Original BWA-meth requires a POSIX host. Use its installed Linux environment");
        String path = System.getenv().getOrDefault("PATH","");
        Path script = executablePath(opts.getOrDefault("bwameth","bwameth.py"),path);
        if (!script.toString().matches("[A-Za-z0-9_./+:-]+"))
            throw new IOException("BWA-meth 0.2.2 inserts its executable path into an internal shell command. Select an installation path containing only letters, digits, slash, dot, underscore, colon, plus or hyphen");
        path = script.getParent() + File.pathSeparator + path;
        return new Runtime(script,executablePath("bwa",path),executablePath("samtools",path),path,
                integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE),log);
    }

    static void run(String op,Map<String,String> opts,Path work,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException,InterruptedException {
        Path source = Path.of(required(opts,op.equals("index") ? "reference" : "index")).toRealPath();
        Path read1 = null,read2 = null;
        if (op.equals("align")) {
            read1=Path.of(required(opts,"read1")).toRealPath();
            if (opts.containsKey("read2")) read2=Path.of(required(opts,"read2")).toRealPath();
        }
        Runtime rt = runtime(opts,dir.resolve("runtime.log"));
        Path versionFile=work.resolve("version.txt");
        try {
            rt.execute(List.of(rt.script.toString(),"--version"),work,versionFile);
        } catch (IOException e) {
            if (Files.isRegularFile(rt.log)) try (var lines=Files.lines(rt.log)) {
                if (lines.anyMatch(line -> line.contains("No module named") || line.contains("bad interpreter") || (line.contains("env:") && line.contains("No such file or directory"))))
                    throw new NoSuchFileException("Missing BWA-meth Python or Python dependencies including toolshed. Restore its 0.2.2 environment");
            }
            throw e;
        }
        String version=Files.readString(versionFile).strip();
        Files.delete(versionFile);
        if (!version.equals("bwa-meth.py 0.2.2"))
            throw new NoSuchFileException("Expected P174 BWA-meth 0.2.2, observed " + version + ". Select the 0.2.2 program with --bwameth");
        manifest.put("upstream_version",version);
        manifest.put("runtime_sha256",Map.of("bwameth.py",hash(rt.script),"bwa",hash(rt.bwa),"samtools",hash(rt.samtools)));
        if (op.equals("index")) {
            try (var raw = new BufferedInputStream(Files.newInputStream(source))) {
                raw.mark(2);
                boolean compressed = raw.read()==31 && raw.read()==139;
                raw.reset();
                try (InputStream in = compressed ? new GZIPInputStream(raw) : raw) { Files.copy(in,work.resolve(REF)); }
            }
            var dictionary = BwaMethAudit.reference(work.resolve(REF));
            rt.execute(List.of(rt.script.toString(),"index",REF),work,null);
            try { BwaMethAudit.index(work,dictionary); }
            catch (NoSuchFileException e) { throw new IOException("Original indexer exited without generating every required index file: " + e.getFile(), e); }
            try (var sums = Files.newBufferedWriter(work.resolve("index.sha256"))) {
                for (String name : INDEX) sums.write(hash(work.resolve(name)) + "  " + name + "\n");
            }
            manifest.put("reference_contigs",dictionary.size());
            manifest.put("source_reference_sha256",hash(source));
        } else align(opts,source,read1,read2,work,rt,manifest,warnings);
        try (var lines = Files.lines(rt.log)) {
            lines.filter(s -> s.stripLeading().startsWith("WARNING:")).distinct().limit(24)
                    .forEach(s -> warnings.add("Upstream " + s.strip()));
        }
    }

    static String defaultGroup(Path first,Path second) {
        String a = sample(first);
        if (second == null) return a;
        String b = sample(second);
        var common = new StringBuilder();
        for (int i=0;i<Math.min(a.length(),b.length());i++) if (a.charAt(i)==b.charAt(i)) common.append(a.charAt(i));
        return common.isEmpty() ? "bm" : common.toString();
    }

    private static String sample(Path file) {
        String s = file.getFileName().toString();
        int dot = s.lastIndexOf('.');
        if (dot>0) s=s.substring(0,dot);
        if (s.endsWith(".fastq")) return s.substring(0,s.length()-6);
        if (s.endsWith(".fq") || s.endsWith(".r1") || s.endsWith(".r2")) return s.substring(0,s.length()-3);
        return s;
    }

    private static String readAlias(Path file,Path work,String stem) throws IOException {
        String name=stem+(BismarkFastqs.gzip(file) ? ".fastq.gz" : ".fastq");
        Files.createSymbolicLink(work.resolve(name),file);
        return name;
    }

    private static void align(Map<String,String> o,Path index,Path first,Path second,Path work,Runtime rt,
                              Map<String,Object> manifest,List<String> warnings) throws IOException,InterruptedException {
        if (!Files.isDirectory(index)) throw new IOException("--index must be the directory produced by bwa-meth index");
        var dictionary=BwaMethAudit.reference(index.resolve(REF));
        BwaMethAudit.index(index,dictionary);
        Path sums=index.resolve("index.sha256");
        if (Files.isRegularFile(sums)) {
            List<String> lines=Files.readAllLines(sums);
            if (lines.size()!=INDEX.size()) throw new IOException("Incorrect number of files in index.sha256");
            for (int i=0;i<INDEX.size();i++) {
                String name=INDEX.get(i);
                if (!lines.get(i).equals(hash(index.resolve(name))+"  "+name)) throw new IOException("Index digest mismatch for "+name+". Rebuild the index");
            }
        } else warnings.add("No index.sha256 was supplied. The external index was checked for file completeness and reference dictionary consistency. Use bwa-meth index to record all component hashes.");
        for (String name : INDEX) Files.createSymbolicLink(work.resolve(name),index.resolve(name));
        boolean interleaved=bool(o,"interleaved",false);
        if (second!=null && (interleaved || Files.isSameFile(first,second)))
            throw new IOException("Supply distinct --read1/--read2 files or one --read1 with --interleaved true");
        var cmd=new ArrayList<>(List.of(rt.script.toString(),"--reference",REF,"--threads",
                ""+integer(o,"threads",6,1,Integer.MAX_VALUE)));
        String group=o.getOrDefault("read-group",defaultGroup(Path.of(o.get("read1")),o.containsKey("read2") ? Path.of(o.get("read2")) : null));
        group=group.replace("\t","\\t");
        if (group.isBlank() || group.contains("'") || !group.chars().allMatch(c -> c>=32 && c<=126))
            throw new IOException("Supply a printable --read-group without single quotes or control characters");
        cmd.addAll(List.of("--read-group",group));
        if (interleaved) cmd.add("--interleaved");
        if (o.containsKey("set-as-failed")) {
            String strand=required(o,"set-as-failed");
            if (!Set.of("f","r").contains(strand)) throw new IOException("--set-as-failed must be f or r");
            cmd.addAll(List.of("--set-as-failed",strand));
        }
        boolean sort=bool(o,"sort-bam",false);
        BwaMethAudit.layout(first,second,interleaved);
        cmd.add(readAlias(first,work,"reads1"));
        if (second!=null) cmd.add(readAlias(second,work,"reads2"));
        Path sam=work.resolve("alignment.sam");
        rt.execute(cmd,work,sam);
        var metrics=BwaMethAudit.alignment(sam,dictionary,first,second,interleaved,false);
        if (sort) {
            Path bam=work.resolve("alignment.bam");
            rt.execute(List.of(rt.samtools.toString(),"sort","-@",""+integer(o,"threads",6,1,Integer.MAX_VALUE),
                    "-o","alignment.bam","alignment.sam"),work,null);
            var ordered=BwaMethAudit.alignment(bam,dictionary,null,null,false,true);
            if (!metrics.equals(ordered)) throw new IOException("Sorted BAM content differs from checked SAM alignments");
        }
        manifest.put("alignment",metrics);
        manifest.put("read1_sha256",hash(first));
        if (second!=null) manifest.put("read2_sha256",hash(second));
        table(work.resolve("metrics.tsv"),List.of("metric","value"),
                metrics.entrySet().stream().map(e -> new String[]{e.getKey(),e.getValue().toString()}).toList());
        if (!metrics.get("unmapped_reverse").equals(0L))
            warnings.add("BWA-meth 0.2.2 emitted " + metrics.get("unmapped_reverse") + " unmapped alignments with the reverse flag (0x4 and 0x10). "
                    + "The original executable retains input-orientation SEQ with flag-oriented qualities. "
                    + metrics.get("unmapped_reverse_symmetric_quality") + " of these quality strings read identically in both directions. "
                    + "Use the original FASTQ to recover these reads and their qualities.");
        if (metrics.get("mapped").equals(0L)) warnings.add("No reads mapped. Check reference build, library type and input reads.");
    }
}
