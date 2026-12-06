/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Named, pickle-free inputs for original pycisTopic topic fitting and upstream topic binarization. */
final class PyCisTopicCli {
    private PyCisTopicCli() { }
    private static final Set<String> FIT=Set.of("matrix","regions","cells","topics","python","out","backend","mallet",
            "workers","iterations","seed","alpha","eta","alpha-by-topic","eta-by-topic","top-topics-coh",
            "select","is-acc","project","timeout-seconds");
    private static final Set<String> BIN=Set.of("matrix","python","out","target","method","ntop","nbins","smooth",
            "thresholds","timeout-seconds");
    private static final String HELP="""
        pycistopic fit --matrix COUNTS.mtx[.gz] --regions REGIONS --cells BARCODES --topics K1,K2 --out NEW_DIR
            [--python PYTHON] [--backend lda|mallet --mallet EXECUTABLE] [--select K]
            [--iterations 150] [--seed 555] [--workers 1] [--alpha 50] [--eta 0.1]
            [--alpha-by-topic true] [--eta-by-topic false] [--top-topics-coh 5] [--is-acc 1]
            [--project cisTopic] [--timeout-seconds SECONDS]
        pycistopic consensus --help
        pycistopic binarize --help
        pycistopic binarize-upstream --matrix WEIGHTS.tsv[.gz] --out NEW_DIR
            [--python PYTHON] [--target region|cell] [--method otsu|yen|li|aucell|ntop]
            [--smooth true] [--ntop 2000] [--nbins 100] [--thresholds THRESHOLDS.tsv]

        Fit expects a general coordinate Matrix Market file, with regions as rows and cells as columns.
        Supply ordered region labels chr:start-end or a BED file, and one barcode per line, without headers.
        The inputs may be gzip-compressed. Original pycisTopic 2.0a0 runs from the selected Python.
        Each candidate produces region-by-topic and cell-by-topic TSVs under results/models/K/.
        Compare results/metrics.tsv before choosing K. --select records an explicit selection.
        results/region-lineage.tsv records each input region and optional BED name, including filtered rows.
        Weight tables contain a feature identifier followed by named topics. Threshold overrides use
        a TSV with headers topic and threshold in normalized weight units. Runtime dependencies or
        inputs that are unavailable return SKIP3. Invalid inputs or failed analyses return FAIL2.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length>0 && args[0].equals("consensus")) return PyCisTopicConsensusCli.run(args,out,err);
        if (args.length>0 && args[0].equals("binarize")) return PyCisTopicBinarizeCli.run(args,out,err);
        if (Arrays.equals(args,new String[]{"--help"}) || (args.length==2 && Set.of("fit","binarize-upstream").contains(args[0]) && args[1].equals("--help"))) {
            out.print(HELP);return 0;
        }
        try {
            if (args.length==0 || !Set.of("fit","binarize-upstream").contains(args[0])) throw new IOException("Choose fit, binarize or binarize-upstream.");
            boolean fit=args[0].equals("fit");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),fit?FIT:BIN);
            Map<String,Object> config=configuration(args[0],opts);
            return runOriginal(opts,config,fit?List.of("matrix","regions","cells"):List.of("matrix","thresholds"),
                    "driver.py",products(config),out,err);
        } catch (Exception invalid) {err.println("FAIL2. "+invalid.getMessage()+" See pycistopic --help.");return 2;}
    }

    static int runOriginal(Map<String,String> opts,Map<String,Object> config,List<String> inputKeys,String driverName,
                           List<String> expectedFiles,PrintStream out,PrintStream err) throws Exception {
        int timeout=opts.containsKey("timeout-seconds")?FollowupSupport.integer(opts,"timeout-seconds",0,1,Integer.MAX_VALUE):0;
        int[] status={2};
        FollowupSupport.externalTransaction(Map.of("out",FollowupSupport.required(opts,"out")),"pycistopic-"+config.get("operation"),(dest,manifest)->{
            Path work=Files.createTempDirectory(dest,".pycistopic-");
            String warning=null;
            try {
                var inputHashes=new LinkedHashMap<String,String>();
                for (String key:inputKeys) {
                    if (!opts.containsKey(key)) continue;
                    Path p=Path.of(opts.get(key)).toRealPath();
                    if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new IOException("Expected readable input file: "+p);
                    config.put(key,p.toString());inputHashes.put(key,FollowupSupport.hash(p));
                }
                String interpreter=opts.getOrDefault("python",windows()?"python":"python3");
                Path python=executable(interpreter);
                manifest.put("python_executable",python.toString());
                if ("mallet".equals(config.get("backend"))) {
                    var mallet=executable(opts.getOrDefault("mallet","mallet"));
                    config.put("mallet",mallet.toString());manifest.put("mallet_launcher_sha256",FollowupSupport.hash(mallet));
                }
                manifest.put("input_sha256",inputHashes);
                NextflowFiles.writeJson(work.resolve("request.json"),config);
                Path script=work.resolve(driverName);
                try (var stream=PyCisTopicCli.class.getResourceAsStream("/org/jlinalg/omics/pycistopic/"+driverName)) {
                    if (stream==null) throw new IOException("Packaged pycisTopic driver is missing.");
                    Files.copy(stream,script);
                }
                manifest.put("driver_sha256",FollowupSupport.hash(script));
                int exit=invoke(python,script,work,dest.resolve("runtime.log"),timeout);
                manifest.put("upstream_exit",exit);
                if (exit==3) throw new Unavailable("Select a Python environment with pycisTopic 2.0a0 and the dependencies for this backend. "+tail(dest.resolve("runtime.log")));
                if (exit!=0) throw new IOException("The upstream process exited "+exit+". "+tail(dest.resolve("runtime.log")));
                for (var entry:inputHashes.entrySet()) {
                    if (!entry.getValue().equals(FollowupSupport.hash(Path.of(config.get(entry.getKey()).toString()))))
                        throw new IOException("Input changed during execution: "+entry.getKey());
                }
                Path results=work.resolve("results");
                audit(results,expectedFiles);
                Path notes=work.resolve("warnings.txt");
                if (Files.isRegularFile(notes)) warning="WARNING. Original pycisTopic returned scientific warnings.\n"+Files.readString(notes);
                Files.move(results,dest.resolve("results"));status[0]=0;
            } catch (NoSuchFileException missing) {
                status[0]=3;warning="SKIP3. Supply the missing file or executable and retry: "+missing.getMessage();
            } catch (Unavailable missing) {
                status[0]=3;warning="SKIP3. "+missing.getMessage();
            } catch (Exception failure) {
                if (failure instanceof InterruptedException) Thread.currentThread().interrupt();
                warning="FAIL2. "+failure+" Inspect runtime.log and correct the matrix, parameters or installation before retrying in a new directory.";
            } finally {
                PredictDbTraining.remove(work);
            }
            manifest.put("options",opts);
            manifest.put("analysis_status",status[0]==3?"skipped":status[0]==2?"failed":warning==null?"completed":"completed-with-warnings");
            if (warning!=null) {Files.writeString(dest.resolve("WARNINGS.md"),warning+"\n");err.println(warning);}
        });
        if (status[0]==0) out.println("Wrote "+Path.of(opts.get("out"),"results"));
        return status[0];
    }

    static Map<String,Object> configuration(String operation,Map<String,String> o) {
        var c=new LinkedHashMap<String,Object>();
        c.put("operation",operation);FollowupSupport.required(o,"matrix");
        if (operation.equals("fit")) {
            FollowupSupport.required(o,"regions");FollowupSupport.required(o,"cells");
            var topics=new LinkedHashSet<Integer>();
            for (String item:FollowupSupport.required(o,"topics").split(",",-1)) {
                int k=Integer.parseInt(item.strip());
                if (k<1 || !topics.add(k)) throw new IllegalArgumentException("Use distinct positive topic counts.");
            }
            c.put("topics",List.copyOf(topics));
            if (o.containsKey("select")) {
                int k=Integer.parseInt(o.get("select"));
                if (!topics.contains(k)) throw new IllegalArgumentException("The selected K must be in --topics.");
                c.put("select",k);
            }
            String backend=o.getOrDefault("backend","lda");
            if (!Set.of("lda","mallet").contains(backend) || (o.containsKey("mallet") && !backend.equals("mallet")))
                throw new IllegalArgumentException("Use --backend lda, or --backend mallet with a MALLET executable.");
            c.put("backend",backend);
            for (var d:Map.of("workers",1,"iterations",150,"seed",555,"top-topics-coh",5,"is-acc",1).entrySet())
                c.put(d.getKey(),FollowupSupport.integer(o,d.getKey(),d.getValue(),d.getKey().equals("seed")?0:1,Integer.MAX_VALUE));
            for (var d:Map.of("alpha",50.0,"eta",0.1).entrySet()) {
                double value=FollowupSupport.number(o,d.getKey(),d.getValue());
                if (!(value>0)) throw new IllegalArgumentException("Use a positive "+d.getKey());
                c.put(d.getKey(),value);
            }
            c.put("alpha-by-topic",FollowupSupport.bool(o,"alpha-by-topic",true));
            c.put("eta-by-topic",FollowupSupport.bool(o,"eta-by-topic",false));
            c.put("project",o.getOrDefault("project","cisTopic"));
        } else {
            String method=o.getOrDefault("method","otsu"),target=o.getOrDefault("target","region");
            if (!Set.of("otsu","yen","li","aucell","ntop").contains(method) || !Set.of("region","cell").contains(target))
                throw new IllegalArgumentException("Choose a supported --method and --target region|cell.");
            c.put("method",method);c.put("target",target);
            c.put("smooth",FollowupSupport.bool(o,"smooth",true));
            c.put("ntop",FollowupSupport.integer(o,"ntop",2000,0,Integer.MAX_VALUE));
            c.put("nbins",FollowupSupport.integer(o,"nbins",100,1,Integer.MAX_VALUE));
        }
        return c;
    }

    private static boolean windows() {return System.getProperty("os.name").startsWith("Windows");}
    private static Path executable(String value) throws IOException {
        Path path=Path.of(value);
        if (path.getParent()!=null || path.isAbsolute() || Files.isRegularFile(path)) {
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path.toAbsolutePath().normalize();
        } else {
            String search=System.getenv("PATH");
            for (String dir:search==null?new String[0]:search.split(java.util.regex.Pattern.quote(File.pathSeparator))) {
                for (String suffix:windows()?List.of("",".exe",".bat",".cmd"):List.of("")) {
                    Path found=Path.of(dir,value+suffix);
                    if (Files.isRegularFile(found) && Files.isExecutable(found)) return found.toAbsolutePath().normalize();
                }
            }
        }
        throw new Unavailable("Provide an installed executable or update PATH: "+value);
    }

    private static class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) {super(message);}
    }
    private static String tail(Path log) throws IOException {
        try (var stream=new RandomAccessFile(log.toFile(),"r")) {
            int n=(int)Math.min(3000,stream.length());byte[] bytes=new byte[n];
            stream.seek(stream.length()-n);stream.readFully(bytes);
            var lines=new String(bytes,java.nio.charset.StandardCharsets.UTF_8).lines().filter(s->!s.isBlank()).toList();
            return lines.isEmpty()?"See runtime.log.":lines.get(lines.size()-1);
        }
    }
    static List<String> products(Map<String,Object> config) {
        List<String> files=new ArrayList<>(List.of("summary.json"));
        if (config.get("operation").equals("fit")) {
            files.add("metrics.tsv");files.add("region-lineage.tsv");files.add("removed-regions.tsv");
            for (Object k:(List<?>)config.get("topics")) for (String label:List.of("cell-topic","topic-region","coherence","marginal-topic","topic-assignments","parameters"))
                files.add("models/"+k+"/"+label+".tsv");
        } else files.add("members.tsv");
        return files;
    }
    private static void audit(Path results,List<String> files) throws IOException {
        for (String name:files) {
            Path path=results.resolve(name);
            if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || Files.size(path)==0)
                throw new IOException("Missing upstream output: "+name);
        }
    }

    private static int invoke(Path python,Path script,Path work,Path log,int seconds) throws Exception {
        var builder=new ProcessBuilder(python.toString(),"-B",script.toString(),work.resolve("request.json").toString())
                .directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("MPLBACKEND","Agg");builder.environment().put("MPLCONFIGDIR",work.resolve("matplotlib").toString());
        builder.environment().put("NUMBA_CACHE_DIR",work.resolve("numba").toString());
        Process process=builder.start();process.getOutputStream().close();
        var children=new HashMap<Long,ProcessHandle>();long start=System.nanoTime();
        try {
            while (!process.waitFor(1,TimeUnit.SECONDS)) {
                OwnedProcesses.descendants(process).forEach(child->children.put(child.pid(),child));
                if (seconds>0 && TimeUnit.NANOSECONDS.toSeconds(System.nanoTime()-start)>=seconds)
                    throw new IOException("Upstream operation exceeded --timeout-seconds "+seconds+".");
            }
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(child->children.put(child.pid(),child));
                process.destroyForcibly();
            }
            for (var child:children.values()) if (child.isAlive()) child.destroyForcibly();
        }
    }
}
