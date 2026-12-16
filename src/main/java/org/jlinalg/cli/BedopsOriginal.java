/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Runs bounded, version-probed operations from the original BEDOPS suite. */
final class BedopsOriginal {
    static final String HELP = """
            bedops wig2bed-original --input INPUT.wig[.gz] --out NEW
                [--zero-indexed true|false] [--do-not-sort true|false] [--max-mem 2G]
            bedops bedmap-original --reference REF.bed --map MAP.bed --operations echo,sum --out NEW
                [--range BASES | --bp-ovr BASES] [--precision 6] [--delimiter tab|CHAR]
                [--skip-unmapped true|false]
            bedops everything-original --inputs FILES.txt --out NEW
            bedops closest-features-original --reference REF.bed --map MAP.bed --out NEW
                [--closest true|false] [--dist true|false] [--no-overlaps true|false] [--delimiter tab|CHAR]
            The roster uses one path per line, relative to its parent or absolute.
            Original outputs are converted.bed, mapped.tsv, everything.bed and closest.tsv.
            bedmap operations: echo,echo-map-id,count,indicator,bases,bases-uniq,bases-uniq-f,
            mean,wmean,sum,min,max,median. The upstream default field separator is a pipe.
            All routes accept --bin-dir DIR, --runtime-version 2.4.41|2.4.42 and --timeout-seconds N.
            The default edition is 2.4.41. Restore the original tools as shown in
            docs/literature/bedops/ORIGINAL.md. Interval inputs for all operations except wig2bed must be BEDOPS-sorted.
            """;
    private static final Set<String> METHODS = Set.of("wig2bed-original","bedmap-original",
            "everything-original","closest-features-original");
    private static final Set<String> STATISTICS = Set.of("echo","echo-map-id","count","indicator",
            "bases","bases-uniq","bases-uniq-f","mean","wmean","sum","min","max","median");
    private BedopsOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if (!METHODS.contains(operation)) {
            err.println("FAIL2. Choose a BEDOPS original command from bedops --help.");
            return 2;
        }
        try {
            var allowed = new HashSet<>(Set.of("out","bin-dir","runtime-version","timeout-seconds"));
            allowed.addAll(switch(operation) {
                case "wig2bed-original" -> List.of("input","zero-indexed","do-not-sort","max-mem");
                case "bedmap-original" -> List.of("reference","map","operations","precision","delimiter","range","bp-ovr","skip-unmapped");
                case "everything-original" -> List.of("inputs");
                default -> List.of("reference","map","delimiter","dist","closest","no-overlaps");
            });
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("BEDOPS",operation,options,out,err,
                    (dir,manifest,warnings) -> execute(operation,options,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bedops " + operation + " --help.");
            return 2;
        }
    }

    private record Job(String program,String result,List<String> flags,List<Path> inputs,boolean stdin) {}

    private static Path readable(Path p) throws IOException {
        Path path = p.toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore readable BEDOPS input " + path);
        return path;
    }

    private static Path file(Map<String,String> options,String name) throws IOException {
        return readable(Path.of(FollowupSupport.required(options,name)));
    }

    private static String delimiter(Map<String,String> o) {
        String sep=o.getOrDefault("delimiter","|");
        if (sep.equals("tab") || sep.equals("\\t")) return "\t";
        if (sep.length()!=1 || sep.equals("\n") || sep.equals("\r"))
            throw new IllegalArgumentException("--delimiter requires tab or one literal character");
        return sep;
    }

    private static Job plan(String op,Map<String,String> o) throws IOException {
        var flags = new ArrayList<String>();
        if (op.equals("wig2bed-original")) {
            if (FollowupSupport.bool(o,"zero-indexed",false)) flags.add("--zero-indexed");
            if (FollowupSupport.bool(o,"do-not-sort",false)) flags.add("--do-not-sort");
            if (o.containsKey("max-mem")) {
                String size = o.get("max-mem");
                if (!size.matches("[1-9][0-9]*[KMG]?") || flags.contains("--do-not-sort"))
                    throw new IllegalArgumentException("--max-mem requires a positive size such as 2G with sorting enabled");
                flags.add("--max-mem="+size);
            }
            return new Job("wig2bed","converted.bed",flags,List.of(file(o,"input")),true);
        }
        flags.add("--ec");
        if (op.equals("everything-original")) {
            flags.add("--everything");
            Path roster = file(o,"inputs");
            var inputs = new ArrayList<Path>();
            for (String line : Files.readAllLines(roster)) {
                if (line.isBlank()) throw new IllegalArgumentException("Empty path in --inputs; supply one BED path per line");
                inputs.add(readable(roster.getParent().resolve(line)));
            }
            if (inputs.isEmpty()) throw new IllegalArgumentException("--inputs roster must contain at least one BED path");
            return new Job("bedops","everything.bed",flags,inputs,false);
        }
        flags.add("--delim");
        flags.add(delimiter(o));
        List<Path> inputs=List.of(file(o,"reference"),file(o,"map"));
        if (op.equals("closest-features-original")) {
            for (String flag:List.of("dist","no-overlaps","closest"))
                if (FollowupSupport.bool(o,flag,false)) flags.add("--"+flag);
            return new Job("closest-features","closest.tsv",flags,inputs,false);
        }
        if (o.containsKey("range") && o.containsKey("bp-ovr"))
            throw new IllegalArgumentException("Choose one overlap rule: --range or --bp-ovr");
        if (o.containsKey("range")) flags.addAll(List.of("--range",Integer.toString(FollowupSupport.integer(o,"range",0,0,Integer.MAX_VALUE))));
        if (o.containsKey("bp-ovr")) flags.addAll(List.of("--bp-ovr",Integer.toString(FollowupSupport.integer(o,"bp-ovr",1,1,Integer.MAX_VALUE))));
        if (o.containsKey("precision")) flags.addAll(List.of("--prec",Integer.toString(FollowupSupport.integer(o,"precision",6,0,Integer.MAX_VALUE))));
        if (FollowupSupport.bool(o,"skip-unmapped",false)) flags.add("--skip-unmapped");
        for (String stat:FollowupSupport.required(o,"operations").split(",",-1)) {
            if (!STATISTICS.contains(stat)) throw new IllegalArgumentException("Unsupported bedmap operation '"+stat+"'. See --help");
            flags.add("--"+stat);
        }
        return new Job("bedmap","mapped.tsv",flags,inputs,false);
    }

    private static Path tool(Path bin,String name) throws IOException {
        Path p=bin.resolve(name);
        if (!Files.isRegularFile(p) && File.separatorChar=='\\') p=bin.resolve(name+".exe");
        if (!Files.isRegularFile(p) || !Files.isExecutable(p))
            throw new VariantScoreAnalysis.Unavailable("Install original "+name+" and supply its BEDOPS --bin-dir");
        return p;
    }

    private static Path bindir(Map<String,String> o,String program) throws IOException {
        if (o.containsKey("bin-dir")) return Path.of(FollowupSupport.required(o,"bin-dir")).toAbsolutePath().normalize();
        for (String dir:System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator))) {
            if (dir.isBlank()) continue;
            Path candidate=Path.of(dir).toAbsolutePath().normalize();
            if (Files.isExecutable(candidate.resolve(program)) || Files.isExecutable(candidate.resolve(program+".exe")))
                return candidate;
        }
        throw new VariantScoreAnalysis.Unavailable("Install the BEDOPS release and provide --bin-dir containing "+program);
    }

    private static int invoke(List<String> command,Path directory,Path bin,Path stdin,Path stdout,
                              Path stderr,int timeout) throws Exception {
        var pb=new ProcessBuilder(command).directory(directory.toFile()).redirectOutput(stdout.toFile());
        if (stderr == null) pb.redirectErrorStream(true); else pb.redirectError(stderr.toFile());
        pb.environment().put("PATH",bin + File.pathSeparator + pb.environment().getOrDefault("PATH",""));
        pb.environment().put("LC_ALL","C");
        pb.environment().put("TMPDIR",directory.toString());
        if (stdin!=null) pb.redirectInput(stdin.toFile());
        Process child;
        try { child=pb.start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start original "+command.get(0)+". Supply a native executable for this operating system"); }
        try {
            if (stdin==null) child.getOutputStream().close();
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original BEDOPS timed out; check inputs or increase --timeout-seconds");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
        }
    }

    private static void execute(String op,Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        String version=o.getOrDefault("runtime-version","2.4.41");
        if (!Set.of("2.4.41","2.4.42").contains(version)) throw new IllegalArgumentException("--runtime-version must be 2.4.41 or 2.4.42");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",7200,1,Integer.MAX_VALUE);
        Job job=plan(op,o);
        Path bin=bindir(o,job.program);
        Path scratch=Files.createDirectory(work.resolve("scratch")).toAbsolutePath();
        Path log=work.getParent().resolve("upstream.log");
        try {
            var hashes=new LinkedHashMap<String,String>();
            var probes=job.stdin ? List.of("wig2bed","convert2bed","sort-bed") : List.of(job.program);
            for (String name:probes) {
                Path executable=tool(bin,name), banner=scratch.resolve("version");
                int status=invoke(List.of(executable.toString(), name.equals("wig2bed") ? "--help":"--version"),
                        scratch,bin,null,banner,null,30);
                if (status!=0 || !Pattern.compile("(?m)^\\s*version:\\s*"+Pattern.quote(version)+"(?:\\s|$)").matcher(Files.readString(banner)).find())
                    throw new VariantScoreAnalysis.Unavailable("Expected "+name+" "+version+" in --bin-dir. Select the matching --runtime-version or restore its original installation");
                hashes.put(name,FollowupSupport.hash(executable));
            }
            m.put("runtime_version",version);
            m.put("runtime_sha256",hashes);
            m.put("upstream_flags",job.flags);
            var paths=new ArrayList<Path>();
            var inputs=new LinkedHashMap<String,String>();
            for (Path raw:job.inputs) {
                if (!inputs.containsKey(raw.toString())) {
                    Object existing = m.get("input_sha256");
                    String digest = job.stdin && existing instanceof Map<?,?> saved && saved.get("input") instanceof String hash
                            ? hash : FollowupSupport.hash(raw);
                    inputs.put(raw.toString(),digest);
                }
                Path path=raw;
                if (raw.getFileName().toString().toLowerCase(java.util.Locale.ROOT).endsWith(".gz")) {
                    path=scratch.resolve("decompressed-"+paths.size());
                    try (var z=new GZIPInputStream(Files.newInputStream(raw))) { Files.copy(z,path); }
                }
                paths.add(path);
            }
            m.put("input_files_sha256",inputs);
            var command=new ArrayList<String>();
            command.add(tool(bin,job.program).toString());command.addAll(job.flags);
            if (!job.stdin) paths.forEach(p->command.add(p.toString()));
            Path output=work.resolve(job.result);
            int code=invoke(command,scratch,bin,job.stdin ? paths.get(0):null,output,log,timeout);
            var errors=new ArrayList<String>();
            String firstMessage="";
            try (var r=Files.newBufferedReader(log)) {
                for(String line;(line=r.readLine())!=null;) {
                    String s=line.strip();
                    if (s.isEmpty()) continue;
                    if (s.startsWith("Warning:")) {
                        warnings.add(s);
                    } else {
                        if (firstMessage.isEmpty()) firstMessage=s;
                        if (errors.size()<4 && (s.startsWith("Error:") || !errors.isEmpty())) errors.add(s);
                    }
                }
            }
            if (code!=0) {
                String reason=errors.isEmpty()?firstMessage:String.join(" ",errors);
                throw new IOException(job.program+" exited "+code+". "+reason+". Inspect upstream.log");
            }
            if (!Files.isRegularFile(output)) throw new IOException("Missing "+job.result+" after upstream completion");
            var digest=java.security.MessageDigest.getInstance("SHA-256");
            long rows=0;
            try (var in=Files.newInputStream(output)) {
                byte[] buffer=new byte[1<<16];
                int last=-1;
                for(int n;(n=in.read(buffer))!=-1;) {
                    digest.update(buffer,0,n);
                    for(int i=0;i<n;i++) if (buffer[i]=='\n') rows++;
                    if (n>0) last=buffer[n-1];
                }
                if (last!=-1 && last!='\n') rows++;
            }
            m.put("output_rows",rows);
            m.put("output_sha256",java.util.HexFormat.of().formatHex(digest.digest()));
            if (rows==0) {
                warnings.add("The original returned no rows. Check input records, genomic coordinate conventions and any overlap filter.");
            } else if (job.program.equals("bedmap") || job.program.equals("closest-features")) {
                // Echoed BED rows may contain tabs, even when the user selects a different separator.
                String sep="(?:"+Pattern.quote(delimiter(o))+"|\\t)";
                Pattern missing=Pattern.compile("(?:^|"+sep+")(?:NA|NAN)(?="+sep+"|$)");
                long missingRows;
                try (var lines=Files.lines(output)) { missingRows=lines.filter(line->missing.matcher(line).find()).count(); }
                m.put("rows_with_literal_NA_or_NAN",missingRows);
                if (missingRows>0) warnings.add(missingRows+" source output rows contain NA or NAN fields. Inspect the mapped scores or neighboring records before summarizing them.");
            }
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
}
