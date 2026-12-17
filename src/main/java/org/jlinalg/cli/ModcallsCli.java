/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** P110 statistics for existing modified-base calls. No base calling or model training. */
public final class ModcallsCli {
    private ModcallsCli() {}

    private static final String HELP = """
        modcalls run --tool modbam2bed --mark 6mA|5mC --bam FILE --reference FASTA --out NEW_DIR
        modcalls run --tool modkit --mark 6mA --bam FILE --reference FASTA --out NEW_DIR
                     [--thresholds 0.995] [--threads 1] [--timeout 3600] [--executable FILE]
        modcalls summarize --tool modbam2bed|modkit --mark 6mA|5mC --bed FILE --out NEW_DIR

        Use sorted existing calls with adjacent .bam.bai and .fai indexes.
        modbam2bed 0.9.1 returns extended 16-column counts, one mark per run.
        Modkit 0.4.2 is for research use. The 6mA profile uses AN at offset zero.
        Set --thresholds to a comma-separated list of probabilities to compare.
        Native Java summarize accepts these uncompressed tab-separated bedMethyl tables.
        Review WARNINGS.md and analysis-status.json. SKIP3 means restore missing inputs
        or a permitted runtime. FAIL2 means correct the reported problem before retrying.
        See docs/literature/modcalls.md for count definitions and examples.
        """;

    private record Config(boolean run,String tool,String mark,String program,String threads,
                          int timeout,List<String> thresholds,Path source,Path reference) {
        boolean kit() { return tool.equals("modkit"); }
        String version() { return kit() ? "0.4.2" : "0.9.1"; }
        String remedy() {
            return "Install "+tool+" "+version()+" and its dependencies in a permitted environment. "
                    +"Set --executable to the working program. If unavailable, skip execution or use "
                    +"modcalls summarize on an existing compatible bedMethyl file."
                    +(kit()?" Use Modkit under its research license only.":"");
        }
        static Config parse(String mode,Map<String,String> m) {
            boolean run=mode.equals("run");
            if (!run && !mode.equals("summarize")) throw new IllegalArgumentException("Select run or summarize");
            String tool=required(m,"--tool"), mark=required(m,"--mark");
            boolean kit=tool.equals("modkit");
            if (!kit && !tool.equals("modbam2bed")) throw new IllegalArgumentException("Select modkit or modbam2bed");
            if (!mark.equals("6mA") && (kit || !mark.equals("5mC")))
                throw new IllegalArgumentException("Use 6mA for modkit or 6mA or 5mC for modbam2bed");
            for (var key:m.keySet()) {
                if (Set.of("--tool","--mark","--out").contains(key)) continue;
                if (!run && key.equals("--bed")) continue;
                if (run && (Set.of("--bam","--reference","--executable","--threads","--timeout").contains(key)
                        || (kit && key.equals("--thresholds")))) continue;
                throw new IllegalArgumentException("Unexpected option for this analysis "+key);
            }
            int t=Integer.parseInt(m.getOrDefault("--threads","1"));
            int timeout=Integer.parseInt(m.getOrDefault("--timeout","3600"));
            if (t<=0 || timeout<=0) throw new IllegalArgumentException("Use positive thread and timeout values");
            List<String> values=new ArrayList<>();
            if (kit && run) {
                Set<Float> seen=new HashSet<>();
                for (String s:m.getOrDefault("--thresholds","0.995").split(",",-1)) {
                    if (!s.matches("(?:0?\\.\\d+|1(?:\\.0+)?)"))
                        throw new IllegalArgumentException("Choose distinct decimal thresholds in (0,1]");
                    var value=new BigDecimal(s);
                    if (value.floatValue()<=0 || !seen.add(value.floatValue()))
                        throw new IllegalArgumentException("Thresholds must be positive and distinct at runtime precision");
                    values.add(value.stripTrailingZeros().toPlainString());
                }
            } else values.add("NA");
            String exe=m.getOrDefault("--executable",tool);
            if (Path.of(exe).getParent()!=null) exe=Path.of(exe).toAbsolutePath().normalize().toString();
            Path source=Path.of(required(m,run?"--bam":"--bed")).toAbsolutePath().normalize();
            Path ref=run ? Path.of(required(m,"--reference")).toAbsolutePath().normalize() : null;
            return new Config(run,tool,mark,exe,Integer.toString(t),timeout,values,source,ref);
        }
        List<String> command(String threshold) {
            if(kit()) return List.of(program,"pileup",source.toString(),"-","--ref",reference.toString(),
                    "--motif","AN","0","--mod-thresholds","a:"+threshold,"--threads",threads);
            return List.of(program,"-e","-m",mark,"-t",threads,reference.toString(),source.toString());
        }
    }

    private static String required(Map<String,String> flags,String name) {
        if (!flags.containsKey(name)) throw new IllegalArgumentException("Missing "+name);
        return flags.get(name);
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String text) { super(text); }
    }

    static String sha256(Path file) throws IOException {
        try {
            var digest=MessageDigest.getInstance("SHA-256");
            try (var stream=new DigestInputStream(Files.newInputStream(file),digest)) {
                stream.transferTo(OutputStream.nullOutputStream());
            }
            return HexFormat.of().formatHex(digest.digest());
        } catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
    }

    private static void invoke(Config cfg,List<String> command,Path output,Path log,boolean probe)
            throws IOException,InterruptedException {
        Process process;
        try {
            process=new ProcessBuilder(command).redirectOutput(output.toFile())
                        .redirectError(log.toFile()).start();
        } catch(IOException e) {
            throw new Missing(cfg.remedy()+" "+e.getMessage());
        }
        try {
            if (!process.waitFor(probe?Math.min(60,cfg.timeout()):cfg.timeout(),TimeUnit.SECONDS))
                throw new IOException("Timeout. Inspect "+log+" and adjust --timeout if appropriate.");
            int exit=process.exitValue();
            if(exit!=0) {
                String msg=cfg.tool()+" exited "+exit+". Inspect "+log;
                if(probe || exit==127) throw new Missing(msg+". "+cfg.remedy());
                throw new IOException(msg+". Check indexes, reference and existing modification tags.");
            }
        } finally {
            if(process.isAlive()) { process.destroyForcibly(); process.waitFor(); }
        }
    }

    private static void probe(Config cfg,Path dir) throws IOException,InterruptedException {
        Path version=dir.resolve("version.txt"), errors=dir.resolve("version.log");
        invoke(cfg,List.of(cfg.program(),"--version"),version,errors,true);
        if (Files.size(version)>4096 || Files.size(errors)>4096) throw new Missing(cfg.remedy());
        String banner=Files.readString(version).strip();
        if (banner.isEmpty()) banner=Files.readString(errors).strip();
        String expected=(cfg.kit()?"mod_kit ":"")+cfg.version();
        if (!banner.equals(expected)) throw new Missing("Unexpected release. Expected "+expected+". "+cfg.remedy());
    }

    private static String field(Object v) { return v.toString().replaceAll("[\\r\\n\\t]+"," "); }
    private static String row(Object... data) {
        StringJoiner line=new StringJoiner("\t","","\n");
        for(Object v:data) line.add(field(v));
        return line.toString();
    }

    private static void process(Config cfg,Path dir,PrintStream output,PrintStream errors)
            throws IOException,InterruptedException {
        Map<Path,String> inputs=new LinkedHashMap<>();
        inputs.put(cfg.source(),"");
        if (cfg.run()) {
            inputs.put(Path.of(cfg.source()+".bai"),"");
            inputs.put(cfg.reference(),"");
            inputs.put(Path.of(cfg.reference()+".fai"),"");
        }
        for(Path p:inputs.keySet()) {
            if(!Files.isRegularFile(p) || !Files.isReadable(p))
                throw new Missing("Restore the missing or unreadable input "+p+" and retry.");
        }
        if(cfg.run()) probe(cfg,dir);
        StringBuilder manifest=new StringBuilder("role\tpath\tsha256\n");
        for (var e:inputs.entrySet()) {
            e.setValue(sha256(e.getKey()));
            manifest.append(row("input",e.getKey(),e.getValue()));
        }
        StringBuilder summary=new StringBuilder("run\ttool\tversion\tmark\tthreshold\tstatus\trows\tcovered\tvalid\tmodified\tcanonical\tother\tfiltered\tfraction\n");
        StringBuilder notes=new StringBuilder();
        int covered=0;
        for(int i=0;i<cfg.thresholds().size();i++) {
            String cutoff=cfg.thresholds().get(i);
            String name="run-"+(i+1);
            Path folder=Files.createDirectory(dir.resolve(name));
            Path table=cfg.source();
            if(cfg.run()) {
                table=folder.resolve("calls.bed");
                var command=cfg.command(cutoff);
                Files.write(folder.resolve("arguments.txt"),command);
                invoke(cfg,command,table,folder.resolve("upstream.log"),false);
                manifest.append(row("raw",dir.relativize(table),sha256(table)));
            }
            Path sites=folder.resolve("sites.tsv");
            ModcallTable.Summary s=ModcallTable.read(table,cfg.tool(),cfg.mark(),sites);
            manifest.append(row("counts",dir.relativize(sites),sha256(sites)));
            String state=s.valid()>0 ? "OK" : "NO_RESULT";
            if (s.valid()>0) covered++;
            else notes.append("* **NO_RESULT** ").append(name)
                    .append(" has no valid calls. Check mark, coverage and probability settings. Do not infer a zero fraction.\n");
            summary.append(row(name,cfg.tool(),cfg.run()?cfg.version():"unverified",cfg.mark(),cutoff,
                    state,s.rows(),s.covered(),s.valid(),s.modified(),s.canonical(),s.other(),s.filtered(),
                    s.valid()==0?"NA":Double.toString((double)s.modified()/s.valid())));
        }
        for(var e:inputs.entrySet()) {
            if (!sha256(e.getKey()).equals(e.getValue())) throw new IOException("Input changed during analysis "+e.getKey());
        }
        String state=covered==0?"NO_RESULT":covered==cfg.thresholds().size()?"complete":"partial";
        if (cfg.run()) notes.append("* Review each upstream.log, including automatic filters. Compare runs only with compatible inputs and settings.\n");
        else notes.append("* Existing table only. Original program version and settings were not verified.\n");
        notes.append("* Fractions use modified / (canonical + modified + other modification). "
                +"No site cutoff or gene classification was applied.\n");
        if (cfg.kit()) notes.append("* Modkit’s modification threshold and its separate canonical-base filter can both affect valid coverage. "
                +"Threshold comparisons do not measure a false-positive rate.\n");
        Files.writeString(dir.resolve("summary.tsv"),summary);
        manifest.append(row("summary","summary.tsv",sha256(dir.resolve("summary.tsv"))));
        Files.writeString(dir.resolve("manifest.tsv"),manifest);
        Files.writeString(dir.resolve("WARNINGS.md"),"# "+state+"\n\n"+notes);
        status(dir,state,0,covered);
        if (!state.equals("complete"))
            errors.println("WARNING: "+state+". Check WARNINGS.md before using any results.");
        output.println("modcalls "+state+". "+covered+" tables have valid calls. Results in "+dir);
    }

    private static void status(Path dir,String state,int code,int tables) throws IOException {
        Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code+
                ",\"tables_with_valid_calls\":"+tables+"}\n",StandardOpenOption.CREATE_NEW);
    }

    public static void main(String[] args) {
        int exit=run(args,System.out,System.err);
        if (exit!=0) System.exit(exit);
    }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP); return 0;}
        Path dir=null;
        try {
            if (args.length==0) throw new IllegalArgumentException("Specify run or summarize. See modcalls --help.");
            var flags=new LinkedHashMap<String,String>();
            for(int i=1;i<args.length;i++) {
                String key=args[i];
                if (key.equals("--no-log") || key.equals("--no-config")) continue;
                if (!key.startsWith("--") || ++i==args.length || args[i].isBlank() || args[i].startsWith("--")
                        || flags.putIfAbsent(key,args[i])!=null)
                    throw new IllegalArgumentException("Check duplicate or missing argument for "+key);
            }
            Path path=Path.of(required(flags,"--out")).toAbsolutePath().normalize();
            Files.createDirectories(path.getParent());
            dir=Files.createDirectory(path);
            process(Config.parse(args[0],flags),dir,out,err);
            return 0;
        } catch(Exception e) {
            if(e instanceof InterruptedException) Thread.currentThread().interrupt();
            boolean skip=e instanceof Missing;
            int code=skip?3:2;
            String state=skip?"SKIP3":"FAIL2";
            String msg=state+" "+field(Objects.toString(e.getMessage(),e.toString()))+
                    " Check inputs and options, then use a new output directory. No results admitted.";
            err.println(msg);
            if(dir!=null) {
                try {
                    Files.writeString(dir.resolve("WARNINGS.md"),"# "+msg+"\n\nDiscard incomplete outputs.\n");
                    status(dir,state,code,0);
                } catch(IOException failure) {err.println("Cannot write diagnostics. "+failure.getMessage());}
            }
            return code;
        }
    }
}
