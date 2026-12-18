/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;

/** Standalone RNA feature counts for archaeal assemblies in P054. */
public final class ArchaealRnaCli {
    private ArchaealRnaCli() {}

    private static final String HELP="""
            archaeal-rna run --genome FILE --runtime DIR --out NEW
              [--tool both|barrnap|trnascan-se] [--timeout-seconds N]
            archaeal-rna count --genome FILE [--rrna FILE] [--trna FILE] --out NEW
            Use an archaeal assembly in FASTA or gzip FASTA. Supply at least one table for count.
            Input tables are barrnap 0.9 default GFF3 and tRNAscan-SE 2.0.9 standard tabular output.
            The run command selects the archaeal models. Use docs/literature/archaeal-rna/install.py.
            Compare counts.tsv with the original MAG table. Distinguish partial rRNAs,
            pseudogenes, distinct predicted tRNA types and amino-acid coverage.
            WARNING. RNA counts alone cannot establish MIMAG quality. Check the input domain.
            SKIP3. Supply missing files or install the pinned Linux dependencies if permitted.
            FAIL2. Check the assembly, identifiers, caller logs, table format and output path.
            See docs/literature/archaeal-rna.md for assumptions and the P054 study check.
            """;
    private static final String LOCK="7dd1cce4005b65975fadd493a62818b8a96077849d6eabebe532313dc3ab823c";
    private static final Map<String,String> MODELS=Map.of(
        "lib/barrnap/db/arc.hmm","6dcb820258e918270e8a989d20a860cb5747de26f9f6480f79df079761bcb285",
        "lib/tRNAscan-SE/models/TRNAinf-arch.cm","ab7a9335d6e888875f5a92a2a4fe83fd9a3d1d536b015109d6d142be770ce0ac",
        "lib/tRNAscan-SE/models/TRNAinf-arch-SeC.cm","5f9d0f01b24ef4c6e2d526bbbebc4e942b963e9ae8d7cc57d22364ed7e12ce4c");
    private static final Set<String> CANONICAL=Set.of("Ala","Arg","Asn","Asp","Cys","Gln","Glu","Gly",
            "His","Ile","Leu","Lys","Met","Phe","Pro","Ser","Thr","Trp","Tyr","Val");
    private static final String NA="NA";

    private static void check(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static Path readable(Path p) throws IOException {
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new NoSuchFileException("Supply a readable file "+p);
        return p;
    }

    static Map<String,Long> genome(Path fasta, Path copy) throws IOException {
        var lengths=new LinkedHashMap<String,Long>();
        var bases=Pattern.compile("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+");
        var names=Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.:|+-]*");
        try (var in=textReader(fasta); var out=Files.newBufferedWriter(copy,StandardOpenOption.CREATE_NEW)) {
            String id=null;
            long n=0;
            for (String row;(row=in.readLine())!=null;) {
                n++;
                if (row.startsWith(">")) {
                    id=row.substring(1).split("\\s+",2)[0];
                    check(names.matcher(id).matches(),"Use simple distinct contig IDs after > on line "+n);
                    check(lengths.putIfAbsent(id,0L)==null,"Repeated FASTA ID "+id);
                } else {
                    check(id!=null && bases.matcher(row).matches(),"Expected IUPAC DNA on FASTA line "+n);
                    lengths.put(id,Math.addExact(lengths.get(id),row.length()));
                }
                out.write(row);
                out.write('\n');
            }
            check(!lengths.isEmpty() && !lengths.containsValue(0L),"Supply nonempty FASTA sequences");
        }
        return lengths;
    }

    static String runtime(Path prefix) throws IOException {
        Path lock=readable(prefix.resolve("linux-64.lock"));
        check(hash(lock).equals(LOCK),"Runtime lock mismatch. Reinstall via archaeal-rna/install.py");
        check(prefix.toString().matches("/[A-Za-z0-9_./-]+"),"Use a Linux prefix without spaces or shell metacharacters");
        Set<String> packages=new HashSet<>();
        for (String line:Files.readAllLines(lock))
            if (line.contains("#")) packages.add(line.substring(line.indexOf('#')+1));
        try (var stream=Files.newDirectoryStream(prefix.resolve("conda-meta"),"*.json")) {
            for (Path p:stream) {
                var value=ScviRecipeJson.parse(Files.readString(p));
                check(value instanceof Map<?,?> m && packages.remove(m.get("sha256")),
                    "Runtime packages changed. Reinstall the original profile");
            }
        }
        check(packages.isEmpty(),"Incomplete pinned environment");
        Set<String> files=new HashSet<>();
        Path index=readable(prefix.resolve("archaeal-rna.sha256"));
        for (String row:Files.readAllLines(index)) {
            String[] f=row.split(" ",2);
            check(f.length==2 && f[0].matches("[0-9a-f]{64}") && files.add(f[1]),"Invalid runtime checksum list");
            Path p=prefix.resolve(f[1]).normalize();
            check(p.startsWith(prefix) && readable(p).toRealPath().startsWith(prefix.toRealPath()) &&
                    hash(p).equals(f[0]),"Runtime file changed "+f[1]);
        }
        for (var e:MODELS.entrySet())
            check(files.contains(e.getKey()) && hash(prefix.resolve(e.getKey())).equals(e.getValue()),
                    "Archaeal model mismatch "+e.getKey());
        for (String binary:List.of("barrnap","tRNAscan-SE","perl","cmsearch","nhmmer","bedtools")) {
            if (!Files.isExecutable(prefix.resolve("bin/"+binary))) throw new NoSuchFileException("Install "+binary);
            check(files.contains("bin/"+binary),"Missing caller identity "+binary);
        }
        return hash(index);
    }

    private static void execute(Path prefix, Path stage, boolean r, long deadline) throws IOException, InterruptedException {
        String app=r?"barrnap":"tRNAscan-SE";
        String bin=prefix.resolve("bin/"+app).toString();
        List<String> cmd=r ? List.of(bin,"--kingdom","arc","--threads","1","input.fa")
                : List.of(bin,"-A","--thread","1","-o","trna.tsv","input.fa");
        var process=new ProcessBuilder(cmd).directory(stage.toFile())
                .redirectOutput(stage.resolve(r?"rrna.gff":"trna.out").toFile())
                .redirectError(stage.resolve(app+".log").toFile());
        var env=process.environment();
        env.clear();
        env.put("PATH",prefix.resolve("bin")+":/usr/bin:/bin");
        env.put("CONDA_PREFIX",prefix.toString());
        env.put("TMPDIR",stage.resolve("tmp").toString());
        env.put("HOME",stage.resolve("tmp").toString());
        env.put("LC_ALL","C");
        env.put("OMP_NUM_THREADS","1");
        Process p;
        try { p=process.start(); }
        catch (IOException ex) { throw new AccessDeniedException("Cannot start "+app+". Check Linux execution permissions"); }
        try {
            p.getOutputStream().close();
            check(p.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS),
                    "Timeout in "+app+". Inspect the logs and increase --timeout-seconds");
            check(p.exitValue()==0,app+" failed with exit code "+p.exitValue()+". Inspect "+app+".log");
        } finally {
            if (p.isAlive()) {
                var children=p.descendants().toList();
                p.destroyForcibly();
                children.forEach(ProcessHandle::destroyForcibly);
                p.waitFor();
            }
        }
    }

    static void validateLog(String log, boolean r, int rows) throws IOException {
        check(!Pattern.compile("(?i)\\b(fatal|error|failed)\\b|not found|can't (open|locate|execute)").matcher(log).find(),
                "The caller reported an error. Inspect the log before using any counts");
        if (r) {
            check(log.contains("This is barrnap 0.9") && log.contains("Using database:") &&
                    log.contains("/arc.hmm") && log.contains("Scanning input.fa for arc rRNA genes") &&
                    log.contains("Found "+rows+" ribosomal RNA features.") && log.contains("[barrnap] Done."),
                    "Confirm barrnap 0.9, the archaeal model and reported feature count");
        } else {
            check(log.contains("tRNAscan-SE v.2.0.9") &&
                    Pattern.compile("(?m)^Search Mode:\\s+Archaeal\\s*$").matcher(log).find() &&
                    log.contains("/TRNAinf-arch.cm") && log.contains("/TRNAinf-arch-SeC.cm"),
                    "Confirm tRNAscan-SE 2.0.9 and its archaeal models");
            check((rows==0)==log.contains("No tRNAs found."),"Check the tRNA no-hit diagnostic and table");
        }
    }

    static String canonical(String type) {
        return switch (type) {
            case "Ile2" -> "Ile";
            case "fMet","iMet" -> "Met";
            default -> CANONICAL.contains(type) ? type : NA;
        };
    }

    private static String row(Object... fields) {
        var parts=new StringJoiner("\t","","\n");
        for (Object v:fields) parts.add(v.toString());
        return parts.toString();
    }

    static void tables(Path stage,List<ArchaealRrna.Hit> rrna,List<ArchaealTrna.Hit> trna,
                       List<String> warnings) throws IOException {
        var values=new LinkedHashMap<String,Object>();
        for (String type:List.of("5S","16S","23S")) {
            values.put("barrnap_"+type,rrna==null ? NA : rrna.stream().filter(x->x.type().equals(type)).count());
            values.put("partial_"+type,rrna==null ? NA : rrna.stream().filter(x->x.type().equals(type) && x.partial()).count());
        }
        if (rrna!=null) {
            try (var out=Files.newBufferedWriter(stage.resolve("rrna-hits.tsv"))) {
                out.write(row("contig","start","end","strand","type","partial","evalue"));
                for (var hit:rrna) out.write(row(hit.contig(),hit.start(),hit.end(),hit.strand(),hit.type(),hit.partial(),hit.score()));
            }
        }
        var types=new TreeMap<String,long[]>();
        var amino=new TreeSet<String>();
        int pseudo=0, active=0;
        if (trna!=null) {
            try (var out=Files.newBufferedWriter(stage.resolve("trna-hits.tsv"))) {
                out.write(row("contig","start","end","strand","type","anticodon","score","note","pseudo","amino_acid"));
                for (var h:trna) {
                    var totals=types.computeIfAbsent(h.type(),k->new long[2]);
                    totals[0]++;
                    String aa=canonical(h.type());
                    if (h.pseudo()) pseudo++;
                    else {
                        totals[1]++;
                        if (!aa.equals(NA)) amino.add(aa);
                    }
                    out.write(row(h.contig(),h.start(),h.end(),h.strand(),h.type(),h.anticodon(),h.score(),h.note(),h.pseudo(),aa));
                }
            }
            try (var out=Files.newBufferedWriter(stage.resolve("types.tsv"))) {
                out.write(row("type","all_calls","non_pseudo","amino_acid"));
                for (var e:types.entrySet()) {
                    if (e.getValue()[1]>0) active++;
                    out.write(row(e.getKey(),e.getValue()[0],e.getValue()[1],canonical(e.getKey())));
                }
            }
        }
        values.put("trna_calls",trna==null ? NA : trna.size());
        values.put("pseudo",trna==null ? NA : pseudo);
        values.put("distinct_types",trna==null ? NA : types.size());
        values.put("types_without_undet",trna==null ? NA : types.size()-(types.containsKey("Undet")?1:0));
        values.put("non_pseudo_types",trna==null ? NA : active);
        values.put("non_pseudo_types_without_undet",trna==null ? NA :
                active-(types.containsKey("Undet") && types.get("Undet")[1]>0 ? 1 : 0));
        values.put("non_pseudo_amino_acids",trna==null ? NA : amino.size());
        Files.writeString(stage.resolve("counts.tsv"),String.join("\t",values.keySet())+"\n"+row(values.values().toArray()));
        if (trna==null || rrna==null) warnings.add("WARNING. NA means that caller was not included. Supply both inputs to compare counts.");
        warnings.add("Counts retain partial rRNAs and all tRNA labels. The study does not define whether pseudo or "
                +"ambiguous calls were excluded from uniq_trna_arc. Inspect types.tsv and compare each definition separately.");
    }

    private static void analyze(Map<String,String> opts, boolean run, Path stage,
                                Map<String,Object> meta, List<String> warnings) throws IOException,InterruptedException {
        boolean r=opts.containsKey("rrna"),t=opts.containsKey("trna");
        Path prefix=null;
        if (run) {
            String tool=opts.getOrDefault("tool","both");
            check(Set.of("both","barrnap","trnascan-se").contains(tool),"Choose both, barrnap or trnascan-se");
            r=!tool.equals("trnascan-se");
            t=!tool.equals("barrnap");
            prefix=Path.of(required(opts,"runtime")).toAbsolutePath().normalize();
            meta.put("runtime_file_index_sha256",runtime(prefix));
            meta.put("package_lock_sha256",LOCK);
            meta.put("archaeal_models_sha256",MODELS);
            check(stage.toString().matches("/[A-Za-z0-9_./-]+"),"Use a simple Linux output path without spaces or shell metacharacters");
            Files.createDirectory(stage.resolve("tmp"));
        } else {
            check(r||t,"Supply --rrna, --trna or both for count");
            warnings.add("WARNING. Table import cannot confirm the caller version, completion or search domain. "
                    +"Verify the original logs and contig provenance, especially for empty tables.");
        }
        var files=new TreeMap<String,Path>();
        files.put("genome",readable(Path.of(required(opts,"genome"))));
        for (var key:List.of("rrna","trna")) if (opts.containsKey(key)) files.put(key,readable(Path.of(opts.get(key))));
        var hashes=new TreeMap<String,String>();
        for (var e:files.entrySet()) hashes.put(e.getKey(),hash(e.getValue()));
        meta.put("input_sha256",hashes);
        var lengths=genome(files.get("genome"),stage.resolve("input.fa"));
        meta.put("contigs",lengths.size());
        meta.put("bases",lengths.values().stream().mapToLong(Long::longValue).sum());
        int timeout=integer(opts,"timeout-seconds",43200,1,604800);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(timeout);
        List<ArchaealRrna.Hit> rrna=null;
        List<ArchaealTrna.Hit> trna=null;
        if (r) {
            if (run) execute(prefix,stage,true,deadline);
            Path path=run ? stage.resolve("rrna.gff") : files.get("rrna");
            check(Files.isRegularFile(path),"Missing barrnap output. Check barrnap.log");
            rrna=ArchaealRrna.parse(path,lengths,warnings);
            if (run) validateLog(Files.readString(stage.resolve("barrnap.log")),true,rrna.size());
            meta.put("rrna_sha256",hash(path));
            meta.put("rrna_features",rrna.size());
        }
        if (t) {
            if (run) execute(prefix,stage,false,deadline);
            Path path=run ? stage.resolve("trna.tsv") : files.get("trna");
            check(Files.isRegularFile(path),"Missing tRNAscan-SE output. Check tRNAscan-SE.log");
            trna=ArchaealTrna.parse(path,lengths,warnings);
            if (run) validateLog(Files.readString(stage.resolve("tRNAscan-SE.log"))+"\n"+
                    Files.readString(stage.resolve("trna.out")),false,trna.size());
            meta.put("trna_sha256",hash(path));
            meta.put("trna_features",trna.size());
        }
        tables(stage,rrna,trna,warnings);
        for (var e:files.entrySet())
            check(hashes.get(e.getKey()).equals(hash(e.getValue())),"Input changed while reading --"+e.getKey());
        Files.delete(stage.resolve("input.fa"));
        if (run) {
            check(runtime(prefix).equals(meta.get("runtime_file_index_sha256")),"Runtime changed during execution");
            FollowupSupport.removeTree(stage.resolve("tmp"));
        }
    }

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream output,PrintStream error) {
        if (args.length==0 || Set.of("-h","--help").contains(args[0]) ||
                args.length>1 && Set.of("run","count").contains(args[0]) && Set.of("-h","--help").contains(args[1])) {
            output.print(HELP);
            return 0;
        }
        int[] exit={0};
        List<String> warnings=new ArrayList<>();
        try {
            if (!Set.of("run","count").contains(args[0])) throw new IllegalArgumentException("Choose run or count");
            boolean run=args[0].equals("run");
            Set<String> keys=run ? Set.of("out","genome","runtime","timeout-seconds","tool")
                    : Set.of("out","genome","rrna","trna");
            var opts=options(Arrays.copyOfRange(args,1,args.length),keys);
            required(opts,"genome");
            if (run) required(opts,"runtime");
            externalTransaction(Map.of("out",required(opts,"out")),"archaeal-rna "+args[0],(root,meta)->{
                Path stage=Files.createDirectory(root.resolve("staging")).toAbsolutePath();
                meta.put("options",opts);
                warnings.add("WARNING. Use a single archaeal assembly. Do not infer MIMAG quality from RNA counts alone. "
                        +"Check completeness, contamination and the original classification separately.");
                String status;
                try {
                    analyze(opts,run,stage,meta,warnings);
                    status="completed";
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Supply readable inputs or install the locked runtime if permitted. Otherwise skip. "
                            :"FAIL2. Check the assembly, feature tables, selected models and caller logs. ")+
                            message(ex)+". See archaeal-rna --help and use a new output folder.");
                }
                try (var files=Files.list(stage)) {
                    for (var f:files.toList()) {
                        String name=f.getFileName().toString();
                        if (exit[0]==0 || Set.of("barrnap.log","tRNAscan-SE.log","trna.out").contains(name))
                            Files.move(f,root.resolve(name));
                    }
                }
                FollowupSupport.removeTree(stage);
                meta.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# archaeal-rna "+args[0]+" — "+status+"\n\n"+
                        String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            error.println("FAIL2. "+message(ex)+". See archaeal-rna --help and choose a new output directory.");
            return 2;
        }
    }
    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
