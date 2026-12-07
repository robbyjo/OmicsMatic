/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Runs the original, fingerprinted SUPPA distribution on local RNA-seq inputs. */
final class SuppaOriginal {
    private SuppaOriginal() {}
    static final String HELP = """
            suppa2 original-events --gtf FILE --out NEW [--format ioe|ioi --events SE,SS,MX,RI,FL
                --boundary S|V --threshold 10 --exon-length 100 --pool-genes true|false]
            suppa2 original-psi --ioe FILE --expression TPM --out NEW [--total-filter 0 --save-tpm true|false]
            suppa2 original-isoform --gtf FILE --expression TPM --out NEW
            suppa2 original-diff --psi FILE1,FILE2 --tpm FILE1,FILE2 --ioe IOE_OR_IOI --out NEW
                [--method empirical|classical --gene-correction true|false --paired true|false
                 --combination true|false --median true|false --area 1000 --lower-bound 0 --alpha 0.05
                 --tpm-threshold 0 --nan-threshold 0 --save-tpm true|false]
            suppa2 original-cluster --dpsi FILE --psivec FILE --groups 1-3,4-6 --out NEW
                [--clustering DBSCAN|OPTICS --metric euclidean|manhattan|cosine --eps 0.05
                 --min-pts 20 --separation 0 --sig-threshold 0.05 --dpsi-threshold 0.05]
            All original operations accept plain or .gz inputs, --release 2.3|2.4 (default 2.3),
            --suppa PATH_TO_suppa.py, --python INTERPRETER, and --timeout-seconds N.
            """;
    private static final Map<String,String> RELEASE=Map.of(
            "2.3","2c7f71331e0df3e56bb28923d3b27ccb774741378f3d904b42b1972d599a6c45",
            "2.4","1199d33f6ef7ab5aa2b379932fd0725e64b55906fa1f8a8a57389554a18f69e7");
    private static final List<String> SOURCES=List.of("eventClusterer.py","eventGenerator.py","fileMerger.py",
            "lib/__init__.py","lib/cluster_tools.py","lib/diff_tools.py","lib/event.py","lib/gtf_store.py",
            "lib/optics.py","lib/tools.py","lib/var_event.py","psiCalculator.py","psiPerGene.py","significanceCalculator.py","suppa.py");
    private static final Map<String,String> COMMANDS=Map.of("original-events","generateEvents","original-psi","psiPerEvent",
            "original-isoform","psiPerIsoform","original-diff","diffSplice","original-cluster","clusterEvents");
    private static final Map<String,String> KEYS=Map.of(
            "original-events","gtf format events boundary threshold exon-length pool-genes",
            "original-psi","ioe expression total-filter save-tpm","original-isoform","gtf expression",
            "original-diff","psi tpm ioe method gene-correction paired combination median area lower-bound alpha tpm-threshold nan-threshold save-tpm",
            "original-cluster","dpsi psivec groups clustering metric eps min-pts separation sig-threshold dpsi-threshold");
    private static final String IOE_HEADER="seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts";

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        try {
            if (!KEYS.containsKey(op)) throw new IllegalArgumentException("Unknown original SUPPA2 operation "+op);
            var options=new HashSet<>(List.of("out","release","python","suppa","timeout-seconds"));
            options.addAll(List.of(KEYS.get(op).split(" ")));
            var opts=FollowupSupport.options(args,options);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"suppa2-"+op,(dir,manifest)->{
                var messages=new ArrayList<String>();
                Path work=Files.createDirectory(dir.resolve("work"));
                Path products=Files.createDirectory(dir.resolve("original"));
                try {
                    execute(op,opts,work,products,manifest,messages);
                } catch (NoSuchFileException e) {
                    code[0]=3;
                    messages.add("SKIP3. "+e.getMessage()+" Restore the input or install the selected SUPPA2 tag and Python dependencies, then retry with a fresh --out.");
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    code[0]=2;
                    messages.add("FAIL2. "+e.getMessage()+" Inspect diagnostics/external.log if present, correct the named inputs or parameters, and choose a fresh --out.");
                } finally {
                    FollowupSupport.removeTree(work);
                }
                if (code[0]!=0) Files.move(products,dir.resolve("diagnostics"));
                String status=code[0]==3?"skipped":code[0]==2?"failed":messages.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",messages);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!messages.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",messages)+"\n");
            });
            Path dir=Path.of(opts.get("out"));
            if (Files.exists(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            if (code[0]==0) out.println("Wrote original SUPPA2 results to "+dir);
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See suppa2 --help.");return 2;}
    }

    private static void execute(String op,Map<String,String> opts,Path work,Path products,
            Map<String,Object> manifest,List<String> warnings) throws Exception {
        String release=choice(opts,"release","2.3","2.3","2.4");
        Path installation=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","suppa2",release);
        String source=opts.getOrDefault("suppa",System.getenv().getOrDefault("SUPPA_SCRIPT",installation.resolve("suppa.py").toString()));
        Path script=Path.of(source).toAbsolutePath().normalize();
        if (!"suppa.py".equals(script.getFileName().toString())) throw new NoSuchFileException("Supply the original suppa.py entrypoint with --suppa.");
        StringBuilder fingerprint=new StringBuilder();
        for (String name:SOURCES) {
            Path p=script.getParent().resolve(name);
            if (!Files.isRegularFile(p)) throw new NoSuchFileException("Missing upstream source "+p);
            fingerprint.append(name).append(' ').append(FollowupSupport.hash(p)).append('\n');
        }
        String digest=HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(fingerprint.toString().getBytes(StandardCharsets.UTF_8)));
        if (!RELEASE.get(release).equals(digest)) throw new NoSuchFileException("The supplied source tree does not match SUPPA2 tag v"+release+". Check --release and --suppa.");
        String python=opts.getOrDefault("python",System.getenv().getOrDefault("SUPPA_PYTHON",
                Files.isExecutable(installation.resolve("bin/python"))?installation.resolve("bin/python").toString():"python3"));
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(python),"-B",script.toString(),COMMANDS.get(op)));
        var hashes=new LinkedHashMap<String,String>();
        var expected=new ArrayList<String>();
        switch (op) {
            case "original-events" -> {
                input(cmd,"-i","gtf",opts,work,hashes);
                String format=choice(opts,"format","ioe","ioe","ioi");
                add(cmd,"-f",format);
                flag(cmd,"-p",opts,"pool-genes");
                if (format.equals("ioi")) {
                    for (String key:List.of("events","boundary","threshold","exon-length")) if (opts.containsKey(key))
                        throw new IllegalArgumentException("--"+key+" applies only to --format ioe.");
                    expected.add("events.ioi");
                } else {
                    List<String> types=split(opts.getOrDefault("events","SE,SS,MX,RI,FL"));
                    if (!Set.of("SE","SS","MX","RI","FL").containsAll(types) || Set.copyOf(types).size()!=types.size())
                        throw new IllegalArgumentException("--events requires unique SE,SS,MX,RI,FL codes.");
                    cmd.add("-e");cmd.addAll(types);
                    String boundary=choice(opts,"boundary","S","S","V");
                    int th=integer(opts,"threshold",10,0);
                    add(cmd,"-b",boundary);add(cmd,"-t",th);add(cmd,"-l",integer(opts,"exon-length",100,1));
                    for (String type:types) for (String name:switch(type){case "SS"->List.of("A3","A5");case "FL"->List.of("AF","AL");default->List.of(type);}) {
                        String base="events_"+name+"_"+(boundary.equals("S")?"strict":"variable_"+th);
                        expected.add(base+".ioe");expected.add(base+".gtf");
                    }
                }
            }
            case "original-psi","original-isoform" -> {
                boolean iso=op.equals("original-isoform");
                input(cmd,iso?"-g":"-i",iso?"gtf":"ioe",opts,work,hashes);
                input(cmd,"-e","expression",opts,work,hashes);
                expected.add(iso?"events_isoform.psi":"events.psi");
                if (!iso) {
                    add(cmd,"-f",number(opts,"total-filter",0,0,Double.MAX_VALUE));
                    if (flag(cmd,"-s",opts,"save-tpm")) expected.add("events.tpm");
                }
            }
            case "original-diff" -> {
                input(cmd,"-i","ioe",opts,work,hashes);
                List<String> psi=split(FollowupSupport.required(opts,"psi")),tpm=split(FollowupSupport.required(opts,"tpm"));
                if (psi.size()<2 || psi.size()!=tpm.size()) throw new IllegalArgumentException("Provide a matched PSI and TPM file per condition for at least two conditions.");
                for (String key:List.of("psi","tpm")) {
                    cmd.add(key.equals("psi")?"-p":"-e");
                    List<String> files=key.equals("psi")?psi:tpm;
                    for (int n=0;n<files.size();n++) cmd.add(stage(key+"-"+n,files.get(n),work,hashes).toString());
                }
                add(cmd,"-m",choice(opts,"method","empirical","empirical","classical"));
                add(cmd,"-a",integer(opts,"area",1000,1));
                add(cmd,"-l",number(opts,"lower-bound",0,0,1));add(cmd,"-al",number(opts,"alpha",0.05,0,1));
                add(cmd,"-th",number(opts,"tpm-threshold",0,0,Double.MAX_VALUE));add(cmd,"-nan",number(opts,"nan-threshold",0,0,1));
                flag(cmd,"-pa",opts,"paired");flag(cmd,"-gc",opts,"gene-correction");flag(cmd,"-c",opts,"combination");
                flag(cmd,"-me",opts,"median");flag(cmd,"-s",opts,"save-tpm");
                expected.addAll(List.of("events.dpsi","events.psivec"));
            }
            case "original-cluster" -> {
                input(cmd,"-d","dpsi",opts,work,hashes);input(cmd,"-p","psivec",opts,work,hashes);
                add(cmd,"-g",FollowupSupport.required(opts,"groups"));add(cmd,"-c",choice(opts,"clustering","DBSCAN","DBSCAN","OPTICS"));
                add(cmd,"-m",choice(opts,"metric","euclidean","euclidean","manhattan","cosine"));
                add(cmd,"-st",number(opts,"sig-threshold",0.05,0,1));add(cmd,"-dt",number(opts,"dpsi-threshold",0.05,0,1));
                add(cmd,"-e",number(opts,"eps",0.05,Double.MIN_VALUE,1));add(cmd,"-n",integer(opts,"min-pts",20,1));
                add(cmd,"-s",number(opts,"separation",0,0,Double.MAX_VALUE));
                expected.addAll(List.of("events.clustvec","events_scores.log"));
            }
            default -> throw new IllegalArgumentException("Unknown original SUPPA2 operation");
        }
        add(cmd,"-o",products.resolve("events").toAbsolutePath());
        manifest.put("release",release);manifest.put("source_sha256",digest);manifest.put("input_sha256",hashes);
        manifest.put("original_command",cmd);manifest.put("python_hash_seed",0);
        int timeout=integer(opts,"timeout-seconds",86400,1);
        ProcessBuilder builder=new ProcessBuilder(cmd).directory(products.toFile()).redirectErrorStream(true).redirectOutput(products.resolve("external.log").toFile());
        builder.environment().put("PYTHONHASHSEED","0");
        Process process;
        try { process=builder.start(); } catch (IOException missing) {throw new NoSuchFileException("Unable to launch "+python+". Set --python to an executable interpreter.");}
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original SUPPA2 timed out after "+timeout+" seconds.");
        } finally {
            if (process.isAlive()) {OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();}
        }
        int issues=0;String first=null;String dependency=null;String last="";
        try (var log=Files.newBufferedReader(products.resolve("external.log"))) {
            for (String line;(line=log.readLine())!=null;) {
                if (!line.isBlank()) last=line;
                if (line.contains("ModuleNotFoundError:") || line.contains("ImportError:")) dependency=line.strip();
                if (line.startsWith("ERROR:") || line.startsWith("WARNING:")) {if (issues++==0) first=line.strip();}
            }
        }
        if (dependency!=null && process.exitValue()!=0) throw new NoSuchFileException(dependency+"; select a Python with numpy, scipy, pandas, statsmodels and scikit-learn.");
        if (process.exitValue()!=0) throw new IOException("Original SUPPA2 exited "+process.exitValue()+". "+(first==null?last:first));
        if (issues>0) warnings.add("Original SUPPA2 logged "+issues+" errors or warnings. First message: "+first+". Review original/external.log for affected entries.");
        var counts=new LinkedHashMap<String,Long>();
        for (String name:expected) validate(products.resolve(name),counts,warnings);
        manifest.put("product_rows",counts);
    }

    static void validate(Path path,Map<String,Long> counts,List<String> warnings) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Missing original output "+path.getFileName());
        String name=path.getFileName().toString();
        long rows=0,missing=0;
        try (var in=Files.newBufferedReader(path)) {
            String first=in.readLine();
            if (first==null) throw new IOException("Empty original output "+name);
            if (name.endsWith(".ioe") && !first.equals(IOE_HEADER)) throw new IOException("Invalid IOE header in "+name);
            if (name.endsWith(".ioi") && !first.equals("seqname\tgene_id\tisoform_id\tinclusion_transcripts\ttotal_transcripts"))
                throw new IOException("Invalid IOI header in "+name);
            if (name.endsWith(".gtf") && !first.startsWith("track name=")) throw new IOException("Invalid event GTF track header in "+name);
            boolean matrix=name.endsWith(".psi") || name.endsWith(".tpm") || name.endsWith(".dpsi") || name.endsWith(".psivec");
            int width=first.split("\t",-1).length+1;
            if (name.endsWith(".clustvec") || name.endsWith(".log")) rows++;
            for (String line;(line=in.readLine())!=null;) {
                rows++;
                if (matrix) {
                    String[] cells=line.split("\t",-1);
                    if (cells.length!=width || cells[0].isBlank()) throw new IOException("Unexpected output width or blank identifier in "+name+" at data row "+rows);
                    for(int j=1;j<width;j++) {
                        if (cells[j].equalsIgnoreCase("nan") || cells[j].equals("NA")) {missing++;continue;}
                        double v=Double.parseDouble(cells[j]);
                        boolean psi=name.endsWith(".psi") || name.endsWith(".psivec");
                        boolean delta=name.endsWith(".dpsi") && j%2==1;
                        boolean probability=name.endsWith(".dpsi") && j%2==0;
                        if (!Double.isFinite(v) || ((psi || probability) && (v<0 || v>1+1e-12))
                                || (delta && Math.abs(v)>1+1e-12) || (name.endsWith(".tpm") && v<0))
                            throw new IOException("Invalid output value in "+name+" at data row "+rows);
                    }
                }
            }
        }
        counts.put(name,rows);
        if (rows==0) warnings.add("Original "+name+" contains only its header. Check that the selected annotation or analysis contains eligible events.");
        if (missing>0) warnings.add("Original "+name+" contains "+missing+" missing values. Check transcript IDs, expression levels and filters. The original NA/nan spellings are preserved.");
    }

    private static List<String> split(String v) {
        List<String> vals=Arrays.stream(v.split(",",-1)).map(String::strip).toList();
        if (vals.contains("")) throw new IllegalArgumentException("Empty item in a comma-separated list.");
        return vals;
    }
    private static void input(List<String> cmd,String arg,String key,Map<String,String> o,Path work,Map<String,String> hashes) throws IOException {
        add(cmd,arg,stage(key,FollowupSupport.required(o,key),work,hashes));
    }
    private static Path stage(String key,String path,Path work,Map<String,String> hashes) throws IOException {
        Path src=Path.of(path).toAbsolutePath().normalize();
        if (!Files.isRegularFile(src)) throw new NoSuchFileException("Missing --"+key+" input "+src);
        hashes.put(key,FollowupSupport.hash(src));
        String name=src.getFileName().toString();
        if (!name.endsWith(".gz")) return src;
        if (name.length()==3) throw new IOException("Compressed input must have a basename before .gz.");
        Path dest=Files.createDirectory(work.resolve(key)).resolve(name.substring(0,name.length()-3));
        try (var raw=Files.newInputStream(src);var in=new GZIPInputStream(raw)) {Files.copy(in,dest);}
        return dest;
    }
    private static void add(List<String> c,String k,Object v) {c.add(k);c.add(v.toString());}
    private static boolean flag(List<String> c,String k,Map<String,String> o,String key) {
        boolean set=FollowupSupport.bool(o,key,false);if (set) c.add(k);return set;
    }
    private static String choice(Map<String,String> o,String key,String fallback,String... values) {
        String v=o.getOrDefault(key,fallback);
        if (!List.of(values).contains(v)) throw new IllegalArgumentException("--"+key+" must be one of "+String.join(",",values));
        return v;
    }
    private static int integer(Map<String,String> o,String key,int fallback,int min) {
        return FollowupSupport.integer(o,key,fallback,min,Integer.MAX_VALUE);
    }
    private static double number(Map<String,String> o,String key,double fallback,double min,double max) {
        double v=FollowupSupport.number(o,key,fallback);
        if (v<min || v>max) throw new IllegalArgumentException("--"+key+" outside supported bounds.");
        return v;
    }
}
