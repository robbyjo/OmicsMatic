/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;

/** Invoke a separately installed Dorado executable for the P110 R10.4.1 SUP 6mA workflow. */
public final class DoradoCli {
    private DoradoCli() {}
    private static final String HELP = """
            dorado 6ma --input signals.pod5 --fasta genome.fa --models DIR --executable PATH --out NEW
                [--device cpu] [--batch-size 1] [--timeout-seconds 86400]
            Use one POD5 or one flat POD5 directory and an uncompressed reference FASTA.
            Supply compatible R10.4.1 E8.2 400 bps DNA at 5 kHz. Check the kit and sample rate.
            Use a separate permitted Dorado 0.7.2 installation and its unpacked models
              dna_r10.4.1_e8.2_400bps_sup@v5.0.0
              dna_r10.4.1_e8.2_400bps_sup@v5.0.0_6mA@v1
            Set --device cuda:0 for a supported GPU. CPU is the tested default.
            Check WARNINGS.md and analysis-status.json before using calls.bam or summary.tsv.
            Sort and index before downstream pileup. This command counts emitted A+a entries.
            It does not apply the separate Modkit threshold. Keep reads and paths private.
            SKIP3. Supply a missing input or permitted runtime. FAIL2. Check versions,
            models, data and resources, then retry in a new directory.
            NO_RESULT. No mapped primary records or no primary modification entries.
            """;
    private static final byte[] POD5={(byte)0x8b,'P','O','D',13,10,26,10};
    private static final Pattern VERSION=Pattern.compile("0\\.7\\.2(?:\\+[A-Za-z0-9.-]+)?");
    private static final String[] COLUMNS="records primary mapped_primary primary_bases adenines calls ml_sum".split(" ");

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("6ma")) throw new IOException("Choose dorado 6ma");
            var opts=options(Arrays.copyOfRange(args,1,args.length),Set.of(
                    "input","fasta","models","executable","device","batch-size","timeout-seconds","out"));
            int[] exit={0};
            var alerts=new ArrayList<String>();
            externalTransaction(opts,"dorado",(dir,manifest)-> {
                Path stage=Files.createDirectory(dir.resolve("work"));
                String status;
                try {
                    var s=basecall(stage,opts,manifest);
                    try (var writer=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
                        row(writer,COLUMNS);
                        row(writer,new String[]{""+s.records(),""+s.primary(),""+s.mappedPrimary(),
                                ""+s.primaryBases(),""+s.adenines(),""+s.calls(),""+s.mlSum()});
                    }
                    Files.move(stage.resolve("calls.bam"),dir.resolve("calls.bam"));
                    boolean empty=s.mappedPrimary()==0 || s.calls()==0;
                    status=empty?"no_result":"completed";
                    if (empty) alerts.add("NO_RESULT. Check reference compatibility, read yield, chemistry and modification tags before continuing.");
                    alerts.add("P110 reports SUP 6mA without model revisions. This run uses SUP v5.0.0 and 6mA v1. Verify chemistry and models before comparing results.");
                    alerts.add("The counts include emitted entries on unmapped primaries. Sort and index calls.bam before pileup. The downstream Modkit threshold is a separate step.");
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    boolean skip=e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    Files.deleteIfExists(dir.resolve("calls.bam"));
                    alerts.clear();
                    alerts.add((skip?"SKIP3. ANALYSIS SKIPPED. Check the model path, permitted installation and input files. ":"FAIL2. ANALYSIS FAILED. ")
                            +Objects.toString(e.getMessage(),e.getClass().getSimpleName())
                            +". See dorado --help and retry in a new directory.");
                } finally {
                    removeTree(stage);
                }
                manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# Dorado — "+status+"\n\n"+String.join("\n\n",alerts)+"\n");
            });
            alerts.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. "+e.getMessage()+". Check dorado --help and use a new output directory.");
            return 2;
        }
    }

    private static DoradoBam.Stats basecall(Path stage,Map<String,String> opts,Map<String,Object> manifest) throws Exception {
        String device=opts.getOrDefault("device","cpu");
        if (!device.matches("cpu|cuda:(?:all|[0-9]+(?:,[0-9]+)*)"))
            throw new IOException("Use --device cpu, cuda:all or cuda: followed by device numbers");
        int batch=integer(opts,"batch-size",device.equals("cpu")?1:0,0,65536);
        int timeout=integer(opts,"timeout-seconds",86400,1,604800);
        Path signal=need(opts,"input"), ref=need(opts,"fasta"), exe=need(opts,"executable"), models=need(opts,"models");
        if (models.toString().contains(",")) throw new IOException("Use a model root without commas");
        var source=signals(signal);
        var sequences=dictionary(ref);
        DoradoModels.check(models);
        Path version=stage.resolve("version.txt");
        invoke(stage,List.of(exe.toString(),"--version"),version,Math.min(60,timeout),true);
        if (Files.size(version)>65536) throw new IOException("Unexpected Dorado version banner");
        String release=release(Files.readString(version));
        manifest.put("study","P110");
        manifest.put("runtime",release);
        manifest.put("device",device);
        manifest.put("batch_size",batch);
        manifest.put("pod5_sha256",source);
        manifest.put("models_sha256",Map.of(DoradoModels.BASE,DoradoModels.BASE_SHA256,DoradoModels.MOD,DoradoModels.MOD_SHA256));
        Path bam=stage.resolve("calls.bam");
        invoke(stage,List.of(exe.toString(),"basecaller",models.resolve(DoradoModels.BASE).toString(),signal.toString(),
                "--modified-bases-models",models.resolve(DoradoModels.MOD).toString(),"--reference",ref.toString(),
                "--device",device,"--batchsize",""+batch),bam,timeout,false);
        if (!(manifest.get("input_sha256") instanceof Map<?,?> inputs)
                || !hash(exe).equals(inputs.get("executable")) || !hash(ref).equals(inputs.get("fasta"))
                || !source.equals(signals(signal)) || Files.isRegularFile(signal) && !source.containsValue(inputs.get("input")))
            throw new IOException("Inputs or executable changed. Restore stable files");
        DoradoModels.check(models);
        if (!Files.isRegularFile(bam,LinkOption.NOFOLLOW_LINKS) || Files.size(bam)==0)
            throw new IOException("No BAM produced. Check signal compatibility, device and available disk space");
        return DoradoBam.inspect(bam,sequences);
    }

    static String release(String banner) throws IOException {
        var lines=banner.lines().map(String::trim).filter(s->!s.isEmpty() && !s.startsWith("[")).toList();
        if (lines.size()!=1 || !VERSION.matcher(lines.get(0)).matches())
            throw new IOException("Expected Dorado 0.7.2. Check --executable and --version");
        return lines.get(0);
    }

    private static Path need(Map<String,String> opts,String key) throws IOException {
        String v=opts.get(key);
        if (v==null || v.isBlank()) throw new NoSuchFileException("Supply --"+key+" from a permitted local installation or input");
        Path p=Path.of(v).toAbsolutePath().normalize();
        boolean ok=switch (key) {
            case "models" -> Files.isDirectory(p);
            case "input" -> Files.isRegularFile(p) || Files.isDirectory(p);
            case "executable" -> Files.isRegularFile(p) && Files.isExecutable(p);
            default -> Files.isRegularFile(p);
        };
        if (!ok || !Files.isReadable(p))
            throw new NoSuchFileException("Restore a readable --"+key+" and any required execute permissions");
        return p;
    }

    static Map<String,String> signals(Path p) throws IOException {
        var hashes=new TreeMap<String,String>();
        if (Files.isDirectory(p)) {
            try (var files=Files.newDirectoryStream(p)) {
                for (var f:files) {
                    String n=f.getFileName().toString().toLowerCase(Locale.ROOT);
                    if (Files.isDirectory(f) || n.endsWith(".fast5"))
                        throw new IOException("Supply a flat POD5 directory without FAST5 files. Place the output elsewhere");
                    if (n.endsWith(".pod5")) signal(f,hashes);
                }
            }
        } else signal(p,hashes);
        if (hashes.isEmpty()) throw new NoSuchFileException("Supply at least one .pod5 input");
        return hashes;
    }

    private static void signal(Path f,Map<String,String> hashes) throws IOException {
        String name=f.getFileName().toString();
        if (!name.endsWith(".pod5") || !Files.isRegularFile(f,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Supply regular files with the .pod5 extension");
        byte[] b=new byte[POD5.length];
        try (var r=new RandomAccessFile(f.toFile(),"r")) {
            if (r.length()<=2*POD5.length) throw new IOException("Restore the complete POD5 file");
            for (long offset:new long[]{0,r.length()-b.length}) {
                r.seek(offset);
                r.readFully(b);
                if (!Arrays.equals(b,POD5)) throw new IOException("Invalid POD5 signature. Check file integrity");
            }
        }
        hashes.put(name,hash(f));
    }

    static Map<String,Integer> dictionary(Path fasta) throws IOException {
        var m=new LinkedHashMap<String,Integer>();
        String contig=null;
        int n=0;
        try (var in=Files.newBufferedReader(fasta)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.startsWith(">")) {
                    if (contig!=null) end(m,contig,n);
                    contig=line.substring(1).split("\\s+",2)[0];
                    n=0;
                } else {
                    if (contig==null) throw new IOException("Provide an uncompressed FASTA beginning with >");
                    for (int i=0;i<line.length();i++)
                        if ("ACGTRYSWKMBDHVNacgtryswkmbdhvn".indexOf(line.charAt(i))<0)
                            throw new IOException("Use IUPAC DNA bases without spaces in the reference sequence");
                    n=Math.addExact(n,line.length());
                }
            }
        }
        if (contig==null) throw new IOException("Empty reference FASTA");
        end(m,contig,n);
        return m;
    }

    private static void end(Map<String,Integer> m,String contig,int n) throws IOException {
        if (contig.isEmpty() || n==0 || m.putIfAbsent(contig,n)!=null)
            throw new IOException("Use unique nonempty FASTA names and nonempty sequences");
    }

    private static void invoke(Path stage,List<String> args,Path target,int seconds,boolean version) throws Exception {
        ProcessBuilder pb=new ProcessBuilder(args).directory(stage.toFile()).redirectOutput(target.toFile());
        if (version) pb.redirectErrorStream(true);
        else pb.redirectError(stage.resolve("runtime.log").toFile());
        var env=pb.environment();
        env.put("TMPDIR",stage.toString());
        env.put("TEMP",stage.toString());
        env.put("TMP",stage.toString());
        if (args.contains("cpu")) {
            env.put("OMP_NUM_THREADS","1");
            env.put("MKL_NUM_THREADS","1");
            env.put("OPENBLAS_NUM_THREADS","1");
        }
        Process child;
        try { child=pb.start(); }
        catch (IOException e) { throw new NoSuchFileException("Cannot start Dorado. Check installation, permissions and shared libraries"); }
        try {
            if (!child.waitFor(seconds,TimeUnit.SECONDS))
                throw new IOException("Dorado timed out. Check compute resources and --timeout-seconds");
            if (child.exitValue()!=0) {
                if (version && Set.of(126,127,-1073741515).contains(child.exitValue()))
                    throw new NoSuchFileException("Dorado runtime cannot load. Restore its original libraries and executable permissions");
                throw new IOException("Dorado exited "+child.exitValue()+". Check the 5 kHz DNA signal, kit, device, models, FASTA and free space");
            }
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
