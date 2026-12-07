/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.jar.JarFile;

final class HaploGrepCli {
    private HaploGrepCli() {}
    static final String HELP = """
        Classify human mitochondrial profiles using the original HaploGrep 2 application
        haplogrep classify-original --input FILE --format hsd|vcf|fasta --release 2.1.16|2.1.25|2.4.0 --out NEW
          [--haplogrep-jar FILE --java FILE --phylotree BUILD --rsrs true|false]
          [--metric kulczynski|hamming|jaccard --hits N --extend-report true|false]
          [--chip true|false --het-level X --mt-contig NAME]
          [--skip-alignment-rules true|false | --fix-nomenclature true|false] [--timeout-seconds N]
        Data may be gzip-compressed. Use only human mitochondrial input and a matching reference.
        2.1.16 and 2.1.25 default to PhyloTree 17, 2.4.0 to 17_FU1. Use --phylotree 17 for unmodified Build 17.
        The newer release supports --het-level (VCF) and --skip-alignment-rules (FASTA).
        2.1.25 supports --fix-nomenclature (FASTA). 2.1.16 produces one top call and its original Overall_Rank score.
        --chip and --mt-contig apply to VCF.
        The unmodified classifications.tsv retains each release's original columns, optional extended fields and covered range.
        See docs/literature/haplogrep2/ADAPTER.md for runtime installation and output checks.
        """;
    private static final Set<String> OPTIONS=Set.of("input","format","release","out","haplogrep-jar","java",
            "phylotree","rsrs","metric","hits","extend-report","chip","het-level","mt-contig",
            "skip-alignment-rules","fix-nomenclature","timeout-seconds");
    private static final Map<String,String> DIGESTS=Map.of(
            "2.1.16","424d17c0e6e9ab4348d06293053a7edfacd24a606790b8badd1391408c48998e",
            "2.1.25","0197ab269bb1cb12cf033c05c8770900b73cc400a3c93573049641d7e5153ad1",
            "2.4.0","f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b");

    record Settings(String release, String format, String tree, boolean rsrs, String metric, int hits,
                    boolean extended, boolean chip, Double heteroplasmy, String mtContig,
                    boolean skipRules, boolean fixRules, int timeout) {
        boolean modern() { return release.equals("2.4.0"); }
        boolean singleHit() { return release.equals("2.1.16"); }
    }

    static Settings settings(Map<String,String> o) throws IOException {
        String release=FollowupSupport.required(o,"release");
        if(!DIGESTS.containsKey(release)) throw new IOException("Choose release 2.1.16, 2.1.25 or 2.4.0");
        boolean modern=release.equals("2.4.0");
        String format=FollowupSupport.required(o,"format").toLowerCase(Locale.ROOT);
        if(!Set.of("hsd","vcf","fasta").contains(format)) throw new IOException("Format must be hsd, vcf or fasta");
        String tree=o.getOrDefault("phylotree",modern?"17_FU1":"17");
        if(!tree.matches("[0-9]+(?:_FU[0-9]+)?")) throw new IOException("Specify an embedded numeric PhyloTree build or 17_FU1");
        String metric=o.getOrDefault("metric","kulczynski");
        if(!Set.of("kulczynski","jaccard","hamming").contains(metric)) throw new IOException("Unknown HaploGrep distance metric: "+metric);
        int hits=FollowupSupport.integer(o,"hits",1,1,Integer.MAX_VALUE);
        if(release.equals("2.1.16") && hits!=1) throw new IOException("HaploGrep 2.1.16 returns one top hit per sample. Use --hits 1 with this release");
        boolean chip=FollowupSupport.bool(o,"chip",false);
        if(!format.equals("vcf") && (chip || o.containsKey("mt-contig") || o.containsKey("het-level")))
            throw new IOException("--chip, --mt-contig and --het-level require VCF input");
        if(o.containsKey("het-level") && !modern) throw new IOException("--het-level is available in 2.4.0 only");
        Double level=o.containsKey("het-level")?FollowupSupport.number(o,"het-level",0.9):null;
        if(level!=null && (level<0 || level>1)) throw new IOException("--het-level must be between 0 and 1");
        if(o.containsKey("skip-alignment-rules") && (!modern || !format.equals("fasta")))
            throw new IOException("--skip-alignment-rules requires 2.4.0 and FASTA");
        if(o.containsKey("fix-nomenclature") && (!release.equals("2.1.25") || !format.equals("fasta")))
            throw new IOException("--fix-nomenclature requires 2.1.25 and FASTA");
        String contig=o.get("mt-contig");
        if(contig!=null && (contig.isBlank() || contig.chars().anyMatch(Character::isWhitespace)))
            throw new IOException("Supply the exact single mitochondrial VCF contig identifier");
        return new Settings(release,format,tree,FollowupSupport.bool(o,"rsrs",false),metric,hits,
                FollowupSupport.bool(o,"extend-report",false),chip,level,contig,
                FollowupSupport.bool(o,"skip-alignment-rules",false),FollowupSupport.bool(o,"fix-nomenclature",false),
                o.containsKey("timeout-seconds")?FollowupSupport.integer(o,"timeout-seconds",1,1,Integer.MAX_VALUE):0);
    }

    static List<String> arguments(Settings s, Path input, Path output) {
        var cmd=new ArrayList<String>();
        if(s.modern()) cmd.add("classify");
        cmd.addAll(List.of("--in",input.toString(),"--format",s.format(),"--out",output.toString(),
                "--phylotree",s.tree(),"--metric",s.metric()));
        if(!s.singleHit()) cmd.addAll(List.of("--hits",Integer.toString(s.hits())));
        if(s.rsrs()) cmd.add("--rsrs");
        if(s.extended()) cmd.add("--extend-report");
        if(s.chip()) cmd.add("--chip");
        if(s.heteroplasmy()!=null) cmd.addAll(List.of("--hetLevel",s.heteroplasmy().toString()));
        if(s.skipRules()) cmd.add("--skip-alignment-rules");
        if(s.fixRules()) cmd.add("--fixNomenclature");
        return cmd;
    }

    private static Path file(Path path, String role) throws IOException {
        if(!Files.exists(path)) throw new NoSuchFileException(role+" unavailable: "+path);
        if(!Files.isRegularFile(path) || !Files.isReadable(path)) throw new IOException("Expected a readable "+role+" file: "+path);
        return path.toAbsolutePath().normalize();
    }

    static void treeResources(Path jar,Settings settings) throws IOException {
        String id=settings.tree()+(settings.rsrs()?"_rsrs":"");
        String tree=(settings.modern()?"":"phylotree/")+"phylotree"+id+".xml";
        String weights=(settings.modern()?"":"weights/")+"weights"+id+".txt";
        try(JarFile release=new JarFile(jar.toFile())) {
            if(release.getJarEntry(tree)==null || release.getJarEntry(weights)==null)
                throw new IOException("The selected release does not contain both reference tree and weights for "+id+
                        ". Select a bundled pair. Build 17 supports rCRS and RSRS in all three qualified releases");
        }
    }

    private static long launch(List<String> cmd, Path privateDir, Path log, int timeout) throws Exception {
        var builder=new ProcessBuilder(cmd).directory(privateDir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for(String key:List.of("JAVA_TOOL_OPTIONS","JDK_JAVA_OPTIONS","_JAVA_OPTIONS")) builder.environment().remove(key);
        Process p=builder.start();
        try {
            p.getOutputStream().close();
            if(timeout>0 && !p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("HaploGrep exceeded --timeout-seconds="+timeout);
            p.waitFor();
        } finally {
            if(p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly();p.waitFor();
            }
        }
        return verifyRuntimeLog(log,p.exitValue());
    }

    static long verifyRuntimeLog(Path log, int exitCode) throws IOException {
        boolean completed=false, missingNative=false;
        long warningCount=0;
        var warning=java.util.regex.Pattern.compile("\\bwarn(?:ing)?\\b",java.util.regex.Pattern.CASE_INSENSITIVE);
        // Match ASCII status markers while preserving the original platform-encoded log.
        try(var lines=Files.newBufferedReader(log,java.nio.charset.StandardCharsets.ISO_8859_1)) {
            for(String line;(line=lines.readLine())!=null;) {
                if(warning.matcher(line).find()) warningCount++;
                if(line.contains("HaploGrep file written to ")) completed=true;
                if(line.contains("UnsatisfiedLinkError") || line.contains("cannot open shared object file")) missingNative=true;
            }
        }
        if(missingNative) throw new NoSuchFileException("The original FASTA native alignment library could not load. Use the release's supported x86-64 Linux/macOS JVM or provide a matching human mitochondrial HSD/VCF");
        if(exitCode!=0 || !completed) throw new IOException("Original HaploGrep did not complete (process exit "+exitCode+"). See runtime.log");
        return warningCount;
    }

    private static void execute(Map<String,String> o, Path stage, Path work, List<String> warnings, Map<String,Object> manifest) throws Exception {
        Settings s=settings(o);
        Path input=file(Path.of(FollowupSupport.required(o,"input")),"human mitochondrial input");
        Path configured=Path.of(o.getOrDefault("haplogrep-jar",System.getenv().getOrDefault("HAPLOGREP2_JAR",
                Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","haplogrep2",s.release(),"haplogrep.jar").toString())));
        Path jar=file(configured,"HaploGrep "+s.release()+" release JAR");
        String expected=DIGESTS.get(s.release());
        if(!FollowupSupport.hash(jar).equals(expected)) throw new NoSuchFileException("Restore the official "+s.release()+" haplogrep.jar with SHA-256 "+expected);
        treeResources(jar,s);
        boolean windows=System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows");
        if(windows && s.format().equals("fasta")) throw new NoSuchFileException("HaploGrep 2 does not bundle a Windows FASTA alignment DLL. Run FASTA on an x86-64 Linux/macOS host or supply HSD/VCF");
        String exe=windows?"java.exe":"java";
        Path java=file(Path.of(o.getOrDefault("java",Path.of(System.getProperty("java.home"),"bin",exe).toString())),"Java executable");
        if(!Files.isExecutable(java)) throw new NoSuchFileException("Java executable cannot be launched: "+java);
        String inputHash=FollowupSupport.hash(input);
        Path staged=work.resolve("input."+s.format());
        var source=HaploGrepFiles.stage(input,staged,s.format(),s.mtContig());
        Path temp=Files.createDirectory(work.resolve("tmp")),report=work.resolve("classifications.tsv");
        Path home=Files.createDirectory(work.resolve("home"));
        List<String> cmd=new ArrayList<>(List.of(java.toString(),"-Djava.awt.headless=true","-Duser.language=en","-Dfile.encoding=UTF-8",
                "-Djava.io.tmpdir="+temp,"-Duser.home="+home,"-jar",jar.toString()));
        cmd.addAll(arguments(s,staged,report));
        Path log=stage.resolve("runtime.log");
        long warningCount=launch(cmd,work,log,s.timeout());
        var checked=HaploGrepFiles.verify(report,source,s.hits(),s.extended(),s.singleHit());
        if(checked.shortRankings()>0) warnings.add("The original returned fewer than "+s.hits()+" ranked hits for "+checked.shortRankings()+" samples. All original ranks are preserved.");
        if(checked.nonfiniteQualities()>0) warnings.add(checked.nonfiniteQualities()+" original classification rows have nonfinite quality. Treat those assignments as unreportable.");
        if(warningCount>0) warnings.add("The original runtime emitted "+warningCount+" warning lines. Review runtime.log.");
        if(!FollowupSupport.hash(input).equals(inputHash) || !FollowupSupport.hash(jar).equals(expected))
            throw new IOException("The supplied mitochondrial data or application JAR changed during classification");
        var metrics=new LinkedHashMap<String,Object>();
        metrics.put("release",s.release()); metrics.put("haplogrep_jar_sha256",expected); metrics.put("input_sha256",inputHash);
        metrics.put("format",s.format()); metrics.put("compressed_input",source.gzip());metrics.put("input_records",source.records());
        metrics.put("phylotree",s.tree());metrics.put("reference",s.rsrs()?"RSRS":"rCRS");metrics.put("metric",s.metric());
        metrics.put("hits_requested",s.hits());metrics.put("classified_samples",checked.samples());metrics.put("ranked_rows",checked.rows());
        metrics.put("nonfinite_original_qualities",checked.nonfiniteQualities());metrics.put("report_sha256",FollowupSupport.hash(report));
        manifest.put("analysis",metrics);
        Files.move(report,stage.resolve("classifications.tsv"));
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==0 || args.length==1 && Set.of("-h","--help","help").contains(args[0])) {out.print(HELP);return 0;}
        try {
            if(!args[0].equals("classify-original")) throw new IOException("Unknown haplogrep operation "+args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"haplogrep-classify-original",(stage,manifest)->{
                Path scratch=Files.createTempDirectory(stage,"haplogrep-").toAbsolutePath();
                var warnings=new ArrayList<String>();
                try {execute(opts,stage,scratch,warnings,manifest);}
                catch(NoSuchFileException e) {code[0]=3;warnings.add("SKIP3. "+e.getMessage()+". See ADAPTER.md for restoration and retry in a new directory.");}
                catch(Exception e) {code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Check the input, options and runtime log, then retry in a new directory.");}
                finally {FollowupSupport.removeTree(scratch);if(code[0]!=0) Files.deleteIfExists(stage.resolve("classifications.tsv"));}
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# HaploGrep 2 "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if(Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0) out.println("Wrote HaploGrep classifications to "+dest);
            return code[0];
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". See haplogrep --help.");return 2;}
    }
}
