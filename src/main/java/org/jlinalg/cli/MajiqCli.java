/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** Licensed MAJIQ v3 build and PSI workflow plus platform-independent retained-intron extraction. */
final class MajiqCli {
    private MajiqCli() {}
    private static final String SETUP="Use an academic MAJIQ v3 installation from the registered upstream download. Provide its prefix with --home and the private license path with --license or MAJIQ_LICENSE_FILE. See docs/majiq.md.";
    private static final Set<String> PSI=Set.of("method","out","home","license","annotation","samples","threads","batch-size","min-experiments","timeout");
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message+" "+SETUP); }
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    majiq --method psi --home PREFIX --annotation GENES.gff3 --samples SAMPLES.tsv --out NEW_DIR
                      Samples TSV columns: sample, group, bam. Paths are relative to the sample sheet or absolute.
                      --license FILE or MAJIQ_LICENSE_FILE. --threads sets build threads (default 2). PSI coverage and quantification each use one thread.
                      Defaults: --batch-size 25 --min-experiments 0.01 --timeout 3600 per stage.
                    majiq --method introns --input MAJIQ_PSI.tsv[.gz] --out NEW_DIR
                      Extract retained-intron identifiers, annotations and per-sample PSI using native Java.
                    """); return 0;
        }
        try {
            var known=new HashSet<>(PSI); known.add("input");
            Map<String,String> o=options(args,known);
            String method=required(o,"method");
            if (!Set.of("psi","introns").contains(method)) throw new IOException("Choose psi or introns.");
            if (!(method.equals("psi") ? PSI : Set.of("method","out","input")).containsAll(o.keySet())) throw new IOException("Unexpected option for "+method);
            var publicOptions=new LinkedHashMap<>(o);
            if (publicOptions.containsKey("license")) publicOptions.put("license","private file supplied");
            int[] code={0};
            externalTransaction(publicOptions,"majiq-"+method,(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work")), results=Files.createDirectory(work.resolve("results"));
                try {
                    var hashes=new LinkedHashMap<Path,String>();
                    Path calls=method.equals("psi") ? psi(o,dir,work,results,hashes,manifest) : track(Path.of(required(o,"input")),hashes);
                    long n=MajiqIntrons.extract(calls,results.resolve("retained-introns.tsv"));
                    manifest.put("retained_intron_rows",n);
                    if (n==0) warn(dir,"No retained-intron rows were present. Check the annotation, coverage, build threshold and input PSI table.");
                    RegenieRuntime.verify(hashes);
                    var sources=new LinkedHashMap<String,String>();
                    hashes.forEach((p,h)->sources.put(p.toString(),h)); manifest.put("source_sha256",sources);
                    Files.move(results,dir.resolve("results"));
                    manifest.put("analysis_status",Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
                } catch (Exception e) {
                    code[0]=e instanceof Unavailable ? 3 : 2;
                    String state=code[0]==3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status",state);
                    warn(dir,"MAJIQ "+state.toUpperCase(Locale.ROOT)+". "+e.getMessage()+" Check the named stage log and retry with a new output directory.");
                } finally {
                    try (var paths=Files.walk(work)) {
                        for (Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            Path dest=Path.of(required(o,"out")).toAbsolutePath().normalize();
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.println("MAJIQ. Read "+dest.resolve("WARNINGS.md"));
            if (code[0]==0) out.println("Results in "+dest);
            return code[0];
        } catch (Exception e) { err.println("MAJIQ FAILED. "+e.getMessage()); return 2; }
    }
    private static void warn(Path dir,String message) throws IOException {
        Path file=dir.resolve("WARNINGS.md");
        if (!Files.exists(file)) Files.writeString(file,"# MAJIQ warnings and required actions\n");
        Files.writeString(file,"\n"+message+"\n",StandardOpenOption.APPEND);
    }
    private static Path track(Path p,Map<Path,String> hashes) throws IOException {
        Path real=p.toRealPath();
        if (!Files.isRegularFile(real)) throw new IOException("Expected regular file "+p);
        hashes.put(real,hash(real)); return real;
    }
    private static Path license(Map<String,String> o,Path home) throws IOException {
        String explicit=o.getOrDefault("license",System.getenv("MAJIQ_LICENSE_FILE"));
        if (explicit!=null && !explicit.isBlank()) {
            Path path=Path.of(explicit);
            if (Files.isReadable(path) && Files.isRegularFile(path)) return path.toRealPath();
            throw new Unavailable("The specified private license is unavailable.");
        }
        for (Path folder:List.of(home.resolveSibling("license"),Path.of("").toAbsolutePath(),Path.of(System.getProperty("user.home")))) {
            if (Files.isDirectory(folder)) try (var list=Files.newDirectoryStream(folder,"majiq_license*")) {
                for (Path p:list) if (Files.isRegularFile(p) && Files.isReadable(p)) return p.toRealPath();
            }
        }
        throw new Unavailable("Missing MAJIQ license.");
    }
    private static void stage(Path exe,String name,List<String> args,Path work,Path dir,Path lic,int threads,int timeout) throws Exception {
        var command=new ArrayList<String>(); command.add(exe.toString()); command.addAll(args);
        Path log=dir.resolve(name+".log");
        ProcessBuilder pb=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().put("MAJIQ_LICENSE_FILE",lic.toString());
        pb.environment().put("PATH",exe.getParent()+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        pb.environment().put("OMP_NUM_THREADS",Integer.toString(threads)); pb.environment().put("OPENBLAS_NUM_THREADS","1");
        Process process;
        try { process=pb.start(); } catch (IOException e) { throw new Unavailable("Could not start MAJIQ."); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException(name+" exceeded --timeout.");
            if (process.exitValue()!=0) {
                try (var lines=Files.lines(log)) {
                    if (lines.map(s->s.toLowerCase(Locale.ROOT)).anyMatch(s->s.contains("license") &&
                            (s.contains("expired") || s.contains("invalid license") || s.contains("license file not found"))))
                        throw new Unavailable("Upstream rejected the license during "+name+".");
                }
                throw new IOException("Upstream "+name+" exited "+process.exitValue()+". See "+log.getFileName()+".");
            }
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
        try (var lines=Files.lines(log)) {
            var warnings=lines.filter(s->s.contains(" WARNING ") || s.contains("[WARNING]") || s.contains("Warning:")).limit(5).toList();
            if (!warnings.isEmpty()) warn(dir,"See "+log.getFileName()+" for MAJIQ warnings before interpreting PSI.\n\n"+String.join("\n",warnings));
        }
    }
    private record Sample(String id,String bamStem) {}
    private static List<Sample> experiments(Path sheet,Path work,Map<Path,String> hashes) throws IOException {
        Path aliases=Files.createDirectory(work.resolve("bams"));
        var names=new ArrayList<Sample>(); var ids=new HashSet<String>(); var inputs=new HashSet<Path>();
        var stems=new HashSet<String>();
        try (var source=MajiqIntrons.reader(sheet); var dest=Files.newBufferedWriter(work.resolve("experiments.tsv"))) {
            if (!"sample\tgroup\tbam".equals(source.readLine())) throw new IOException("Use sample, group and bam as the three tab-separated sample-sheet columns.");
            dest.write("group\tpath\n");
            for (String line; (line=source.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=3 || !f[0].matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") || f[1].isBlank() || f[2].isBlank() || !ids.add(f[0]))
                    throw new IOException("Invalid or duplicate sample ID, group or BAM in sample sheet.");
                Path bam=track(sheet.getParent().resolve(f[2]),hashes);
                if (!inputs.add(bam)) throw new IOException("Duplicate BAM "+bam);
                String filename=bam.getFileName().toString();
                if (!filename.toLowerCase(Locale.ROOT).endsWith(".bam")) throw new IOException("Supply BAM files for the PSI workflow.");
                String stem=filename.substring(0,filename.length()-4);
                Path sourceBam=bam;
                if (!stems.add(stem)) {
                    stem="majiq-input-"+names.size()+"-"+f[0];
                    while (!stems.add(stem)) stem+="_";
                    sourceBam=aliases.resolve(stem+".bam");
                    try { Files.createLink(sourceBam,bam); }
                    catch (FileSystemException unsupported) { Files.copy(bam,sourceBam); }
                }
                dest.write(f[1]+"\t"+sourceBam+"\n"); names.add(new Sample(f[0],stem));
            }
        }
        if (names.isEmpty()) throw new IOException("The sample sheet has no experiments.");
        return names;
    }

    private static Path psi(Map<String,String> o,Path dir,Path work,Path results,Map<Path,String> hashes,Map<String,Object> manifest) throws Exception {
        Path home=Path.of(required(o,"home")).toAbsolutePath().normalize(),exe=home.resolve("bin/majiq");
        if (!Files.isExecutable(exe)) throw new Unavailable("Missing MAJIQ executable.");
        track(exe,hashes);
        Path lic=license(o,home);
        int threads=integer(o,"threads",2,1,256), timeout=integer(o,"timeout",3600,1,604800), batch=integer(o,"batch-size",25,1,10000);
        double minimum=number(o,"min-experiments",0.01);
        if (minimum<=0 || minimum>=1 && minimum!=Math.rint(minimum)) throw new IOException("Use a positive fraction below one or an integer experiment count for --min-experiments.");
        stage(exe,"version",List.of("--version"),work,dir,lic,threads,30);
        String version=Files.readString(dir.resolve("version.log")).strip();
        if (!version.matches("majiq 3\\.0\\.25\\.dev1\\+g5dd09f4b[0-9a-f]*"))
            throw new Unavailable("The installed MAJIQ edition differs from the qualified academic revision 5dd09f4.");
        manifest.put("runtime_version",version);
        Path annotation=track(Path.of(required(o,"annotation")),hashes);
        var names=experiments(track(Path.of(required(o,"samples")),hashes),work,hashes);
        String cpu=Integer.toString(threads),min=minimum>=1 ? Long.toString((long)minimum) : Double.toString(minimum);
        stage(exe,"build",List.of("build","--all-introns","--min-experiments",min,"--nthreads",cpu,annotation.toString(),"experiments.tsv","build"),work,dir,lic,threads,timeout);
        var batches=new ArrayList<String>();
        for (int first=0;first<names.size();first+=batch) {
            List<Sample> subset=names.subList(first,Math.min(first+batch,names.size()));
            String prefix="batch-"+(batches.size()+1),store=prefix+".psicov.zarr";
            var cmd=new ArrayList<>(List.of("psi-coverage","--nthreads","1","--prefixes"));
            cmd.addAll(subset.stream().map(Sample::id).toList()); cmd.addAll(List.of("--","build/splicegraph.zarr",store));
            for (Sample sample:subset) cmd.add("build/"+sample.bamStem()+".sj");
            stage(exe,prefix,cmd,work,dir,lic,1,timeout); batches.add(store);
        }
        Path calls=results.resolve("psi.tsv");
        var cmd=new ArrayList<>(List.of("psi","--splicegraph","build/splicegraph.zarr","--output-tsv",calls.toString(),
                "--quantiles","0.025","0.5","0.975","--nthreads","1","--"));
        cmd.addAll(batches); stage(exe,"psi",cmd,work,dir,lic,1,timeout);
        checkCoverage(calls,names.stream().map(Sample::id).toList());
        manifest.put("psi_threads",1);
        manifest.put("samples",names.stream().map(Sample::id).toList()); manifest.put("psi_coverage_batches",batches.size()); manifest.put("min_experiments",minimum);
        return calls;
    }

    /** The upstream parallel writer sometimes completed with empty columns for covered samples. */
    static void checkCoverage(Path calls,List<String> samples) throws IOException {
        try (var in=MajiqIntrons.reader(calls)) {
            String line;
            do { line=in.readLine(); } while (line!=null && (line.isBlank() || line.startsWith("#")));
            if (line==null) throw new IOException("The PSI run produced no header.");
            List<String> columns=Arrays.asList(line.split("\t",-1));
            int[] coverage=new int[samples.size()], psi=new int[samples.size()];
            boolean[] sawCoverage=new boolean[samples.size()], sawPsi=new boolean[samples.size()];
            for (int i=0;i<samples.size();i++) {
                coverage[i]=columns.indexOf(samples.get(i)+" raw_coverage"); psi[i]=columns.indexOf(samples.get(i)+" raw_psi_mean");
                if (coverage[i]<0 || psi[i]<0) throw new IOException("Missing upstream output column for "+samples.get(i));
            }
            while ((line=in.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] fields=line.split("\t",-1);
                if (fields.length!=columns.size()) throw new IOException("Incomplete PSI output row");
                for (int i=0;i<samples.size();i++) {
                    if (!sawCoverage[i]) sawCoverage[i]=hasFiniteValue(fields[coverage[i]]);
                    if (!sawPsi[i]) sawPsi[i]=hasFiniteValue(fields[psi[i]]);
                }
            }
            for (int i=0;i<samples.size();i++) if (!sawCoverage[i] || !sawPsi[i])
                throw new IOException("No reportable raw coverage or PSI for "+samples.get(i)+". Check the alignments, annotation and MAJIQ stage logs before interpreting this sample.");
        }
    }
    private static boolean hasFiniteValue(String field) {
        for (String part:field.split(";",-1))
            if (!part.isEmpty() && !part.equals(".") && !part.equalsIgnoreCase("NA") && !part.equalsIgnoreCase("nan")
                    && Double.isFinite(Double.parseDouble(part))) return true;
        return false;
    }
}
