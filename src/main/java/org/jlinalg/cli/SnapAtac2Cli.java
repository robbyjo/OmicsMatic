/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Study-era SnapATAC2 chromatin accessibility workflows. */
final class SnapAtac2Cli {
    private SnapAtac2Cli() {}
    private static final String CURRENT = "2.4.0", EARLY = "1.99.99.3";
    private static final Set<String> COMMON = Set.of("out","version","python","timeout-seconds");
    private static final Set<String> QC = Set.of("fragments","chrom-sizes","annotation","min-fragments","min-tsse","qc-rule");
    private static final Set<String> FILES = Set.of("fragments","chrom-sizes","annotation","input","blacklist","bam","barcodes");
    private static final Map<String,List<String>> REQUIRED = Map.of(
            "qc",List.of("fragments","chrom-sizes","annotation"), "qc-native",List.of("fragments","chrom-sizes","annotation"),
            "doublets",List.of("input","blacklist"), "cluster",List.of("input","blacklist"),
            "gene-activity",List.of("input","annotation"), "fragments",List.of("bam"));
    private static final Map<String,Set<String>> EXTRA = Map.of(
            "qc",QC, "qc-native",Set.of("fragments","chrom-sizes","annotation","min-fragments","min-tsse","qc-rule","bin-size","exclude-chroms"),
            "doublets",Set.of("input","blacklist","seed","threshold","threshold-mode"),
            "fragments",Set.of("bam","barcode-tag","barcode-regex","min-mapq","chunk-size"),
            "gene-activity",Set.of("input","annotation","barcodes"),
            "cluster",Set.of("input","blacklist","barcodes","level","components","neighbors","min-cluster-size","resolutions","chromosomes","seed"));
    private static final String HELP = """
            snapatac2 fragments --bam READS.bam --out NEW [--barcode-tag CB | --barcode-regex REGEX]
            snapatac2 qc --version 2.4.0|1.99.99.3 --fragments FILE --chrom-sizes FILE --annotation FILE --out NEW
            snapatac2 qc-native --version 2.4.0|1.99.99.3 --fragments FILE --chrom-sizes FILE --annotation FILE --out NEW
            snapatac2 doublets --input QC.h5ad --blacklist BED --out NEW [--threshold-mode probability|score] [--threshold 0.5]
            snapatac2 gene-activity --input FILE.h5ad --annotation FILE --out NEW [--barcodes FILE]
            snapatac2 cluster --input FILE.h5ad --blacklist BED --level 1|2|3|4 --out NEW [--barcodes FILE]

            For QC, set --min-fragments N, --min-tsse X, and --qc-rule both-pass|either-pass.
            Both QC editions accept GTF or GFF3 transcript rows with chromosome, coordinates and strand.
            Study presets are 1000/10 for 2.4.0 and 1500/2 for 1.99.99.3, both-pass.
            qc-native can also write sparse tiles with --bin-size N and --exclude-chroms LIST.
            BAM conversion uses paired reads, Tn5 shifts +4/-5 and --min-mapq 30. --chunk-size controls sorting.
            The author doublet-removal script calls cells with probability >0.5. Choose score to threshold raw scores.
            Clustering accepts --components N, --neighbors N, --min-cluster-size N, --resolutions 0.1,0.2 and --seed N.
            Use --chromosomes chr1,chr2,... for a custom clustering genome. The default is mouse chr1–chr19,chrX,chrY.
            Provide barcode subsets as a one-column TSV with header barcode. Clustering processes one chosen parent group.
            Original commands take --python EXECUTABLE and --timeout-seconds N. Only qc-native runs entirely in Java.
            Read WARNINGS.md on a skip (exit 3) or invalid/unreportable result (exit 2). Select a new output directory on retry.
            """;
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String op = args[0];
        try {
            if (!REQUIRED.containsKey(op)) throw new IOException("Unknown operation. Check snapatac2 --help.");
            String destination = null;
            for (int i = 1; i < args.length; i++) if (args[i].equals("--out")) {
                if (destination != null || ++i == args.length || args[i].isBlank() || args[i].startsWith("--"))
                    throw new IOException("Supply one --out NEW.");
                destination = args[i];
            }
            if (destination == null) throw new IOException("Supply --out NEW.");
            int[] result = {2};
            FollowupSupport.externalTransaction(Map.of("out",destination),"snapatac2-"+op,(dir,manifest)->{
                Path work = Files.createTempDirectory(dir,".snapatac2-");
                var warnings = new ArrayList<String>();
                String status;
                try {
                    var allowed = new HashSet<>(COMMON);
                    allowed.addAll(EXTRA.get(op));
                    var opts = new LinkedHashMap<>(FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed));
                    opts.putIfAbsent("version",CURRENT);
                    validate(op,opts);
                    manifest.put("options",opts);
                    manifest.put("source_version",opts.get("version"));
                    manifest.put("engine",op.equals("qc-native") ? "native-java" : "upstream");
                    var inputs = new LinkedHashMap<String,Path>();
                    var hashes = new LinkedHashMap<Path,String>();
                    var provenance = new LinkedHashMap<String,String>();
                    for (String key : FILES) if (opts.containsKey(key)) {
                        Path input = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
                        if (!Files.isRegularFile(input) || !Files.isReadable(input)) throw new Unavailable("Restore readable --"+key+" input at "+input);
                        input=input.toRealPath();
                        inputs.put(key,input);
                        if (!hashes.containsKey(input)) hashes.put(input, FollowupSupport.hash(input));
                        provenance.put(key,hashes.get(input));
                    }
                    manifest.put("input_sha256",provenance);
                    Path products = work.resolve("results");
                    if (op.equals("qc-native")) SnapAtac2Native.run(opts,inputs,products);
                    else execute(op,opts,inputs,work,dir.resolve("original.log"),manifest);
                    status=verify(products,op,opts.get("version"),warnings);
                    RegenieRuntime.verify(hashes);
                    Files.move(products,dir.resolve("results"));
                    result[0]=status.equals("unreportable") ? 2 : 0;
                    if (result[0] == 2) warnings.add(0,"FAIL2. No reportable analysis. Review the retained diagnostics and retry with eligible inputs.");
                } catch (Unavailable e) {
                    status="skipped"; result[0]=3; warnings.add(0,"SKIP3. "+e.getMessage());
                } catch (IOException | IllegalArgumentException e) {
                    status="failed"; result[0]=2; warnings.add(0,"FAIL2. "+e.getMessage()+" Correct the input or runtime and retry in a new directory.");
                } finally { PredictDbTraining.remove(work); }
                manifest.put("analysis_status",status);
                if (!warnings.isEmpty()) { Files.write(dir.resolve("WARNINGS.md"),warnings); warnings.forEach(err::println); }
            });
            if (result[0]==0) out.println("Wrote SnapATAC2 "+op+" results to "+Path.of(destination,"results"));
            return result[0];
        } catch (Exception e) { err.println("SnapATAC2 FAIL2. "+e.getMessage()+" Check snapatac2 --help."); return 2; }
    }

    private static void validate(String op, Map<String,String> opts) throws IOException {
        for (String key : REQUIRED.get(op)) FollowupSupport.required(opts,key);
        String version=opts.get("version");
        if (!Set.of(CURRENT,EARLY).contains(version)) throw new IOException("Select 2.4.0 or 1.99.99.3.");
        if (op.startsWith("qc")) {
            FollowupSupport.integer(opts,"min-fragments",version.equals(CURRENT) ? 1000 : 1500,0,Integer.MAX_VALUE);
            double score=FollowupSupport.number(opts,"min-tsse",version.equals(CURRENT) ? 10 : 2);
            if (!Double.isFinite(score) || score<0 || !Set.of("both-pass","either-pass").contains(opts.getOrDefault("qc-rule","both-pass")))
                throw new IOException("Supply a nonnegative finite TSSe threshold and a supported --qc-rule.");
            if (op.equals("qc-native")) {
                if (opts.containsKey("python") || opts.containsKey("timeout-seconds")) throw new IOException("--python and --timeout-seconds apply to the original runtime.");
                if (opts.containsKey("bin-size")) FollowupSupport.integer(opts,"bin-size",500,1,Integer.MAX_VALUE);
                if (opts.containsKey("exclude-chroms") && !opts.containsKey("bin-size")) throw new IOException("--exclude-chroms requires --bin-size.");
            }
        } else if (!version.equals(CURRENT)) throw new IOException(op+" is qualified with SnapATAC2 2.4.0. Use qc or qc-native for 1.99.99.3.");
        if (op.equals("fragments")) {
            if (opts.containsKey("barcode-tag") && opts.containsKey("barcode-regex")) throw new IOException("Select one barcode source.");
            FollowupSupport.integer(opts,"min-mapq",30,0,255);
            FollowupSupport.integer(opts,"chunk-size",50000000,1,Integer.MAX_VALUE);
        }
        if (op.equals("doublets")) {
            double threshold=FollowupSupport.number(opts,"threshold",0.5);
            if (!(threshold>=0 && threshold<=1) || !Set.of("probability","score").contains(opts.getOrDefault("threshold-mode","probability")))
                throw new IOException("Select score or probability and a finite threshold between zero and one.");
        }
        if (op.equals("cluster")) {
            int level=FollowupSupport.integer(opts,"level",1,1,4);
            FollowupSupport.integer(opts,"components",level<=2 ? 50 : 30,1,Integer.MAX_VALUE);
            FollowupSupport.integer(opts,"neighbors",50,1,Integer.MAX_VALUE);
            FollowupSupport.integer(opts,"min-cluster-size",50,1,Integer.MAX_VALUE);
        }
        if (opts.containsKey("seed")) FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
    }

    private static void execute(String op, Map<String,String> opts, Map<String,Path> inputs, Path work, Path log,
                                Map<String,Object> manifest) throws IOException {
        String version=opts.get("version");
        String env="SNAPATAC2_PYTHON_"+version.replace('.','_');
        Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","snapatac2",version,"bin","python");
        String python=FollowupSupport.executable(opts.getOrDefault("python",System.getenv().getOrDefault(env,installed.toString())));
        String hint="Install the documented "+version+" environment or set --python or "+env+". See docs/literature/snapatac2/WORKFLOW.md.";
        String resource=Set.of("qc","doublets").contains(op) ? "workflow.py" : "pipeline.py";
        Path script=work.resolve(resource);
        try (var in=SnapAtac2Cli.class.getResourceAsStream("/org/jlinalg/omics/snapatac2/"+resource)) {
            if (in==null) throw new IOException("Restore the complete JAR containing "+resource);
            Files.copy(in,script);
        }
        manifest.put("workflow_sha256",FollowupSupport.hash(script));
        var command=new ArrayList<>(List.of(python,"-B",script.toString(),op,"--out",work.resolve("results").toString()));
        opts.forEach((k,v)->{if (!Set.of("out","python","timeout-seconds").contains(k)) {
            command.add("--"+k);command.add(inputs.containsKey(k) ? inputs.get(k).toString() : v);
        }});
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var builder=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONNOUSERSITE","1");
        Process process;
        try { process=builder.start(); } catch(IOException e) { throw new Unavailable(hint+" "+e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("SnapATAC2 exceeded the timeout. Inspect original.log.");
            if (process.exitValue()!=0) {
                String last="";
                try (var reader=Files.newBufferedReader(log)) {
                    for (String line; (line=reader.readLine())!=null;) if (!line.isBlank()) last=line.strip();
                }
                last=last.substring(0,Math.min(last.length(),1600));
                if (process.exitValue()==3) throw new Unavailable(last+" "+hint);
                throw new IOException("Original workflow exited "+process.exitValue()+". "+last+" Inspect original.log.");
            }
        } catch (InterruptedException e) { Thread.currentThread().interrupt(); throw new IOException("Interrupted while waiting for SnapATAC2.",e); }
        finally { if (process.isAlive()) {
            OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
            process.destroyForcibly().onExit().join();
        }}
    }

    static String verify(Path products, String op, String version, List<String> warnings) throws IOException {
        Path summary=products.resolve("run.json");
        if (!Files.isDirectory(products,LinkOption.NOFOLLOW_LINKS) || !Files.isRegularFile(summary,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Missing completed SnapATAC2 results manifest.");
        var run=RegenieRuntime.object(summary);
        if (!op.equals(run.get("operation")) || !version.equals(run.get("version")) || !(run.get("status") instanceof String status)
                || !Set.of("completed","completed-with-warnings","unreportable").contains(status)
                || !(run.get("warnings") instanceof List<?> notes) || notes.stream().anyMatch(x->!(x instanceof String s)||s.isBlank())
                || status.equals("completed") != notes.isEmpty() || !(run.get("outputs_sha256") instanceof Map<?,?> digests))
            throw new IOException("Invalid SnapATAC2 result metadata.");
        var seen=new HashSet<String>();
        try (var paths=Files.list(products)) {
            for (Path p:paths.toList()) if (!p.equals(summary)) {
                String name=p.getFileName().toString();
                if (!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS) || !FollowupSupport.hash(p).equals(digests.get(name)))
                    throw new IOException("Unexpected or changed SnapATAC2 result "+name);
                seen.add(name);
            }
        }
        if (!seen.equals(digests.keySet())) throw new IOException("Missing claimed SnapATAC2 result file.");
        var expected=switch(op) {
            case "qc","qc-native" -> List.of("qc.tsv");
            case "doublets" -> List.of("doublets.tsv","singlets.tsv");
            case "fragments" -> List.of("fragments.tsv.gz","alignment-statistics.txt");
            case "cluster" -> List.of("clusters.tsv","resolutions.tsv","cluster.h5ad");
            case "gene-activity" -> List.of("activity.h5ad");
            default -> throw new IOException("Unknown result operation.");
        };
        if (!seen.containsAll(expected) || (!status.equals("unreportable") && ((op.equals("qc") && !seen.contains("qc.h5ad"))
                || (op.equals("doublets") && !seen.contains("doublets.h5ad"))))) throw new IOException("Incomplete "+op+" results.");
        for (String name : seen) if (name.endsWith(".h5ad")) {
            try (var in = Files.newInputStream(products.resolve(name))) {
                byte[] signature={(byte) 0x89, 'H','D','F',13,10,26,10};
                if (!Arrays.equals(signature,in.readNBytes(signature.length)))
                    throw new IOException("Invalid HDF5 signature in "+name);
            }
        }
        String table=op.startsWith("qc") ? "qc.tsv" : op.equals("doublets") ? "doublets.tsv" : null;
        if (table != null) {
            String required=op.startsWith("qc") ? "barcode\tn_fragment\ttsse\tfrac_dup\tfrac_mito\tkeep"
                    : "barcode\tdoublet_score\tdoublet_probability\tcalled_doublet";
            try (var reader=Files.newBufferedReader(products.resolve(table))) {
                if (!required.equals(reader.readLine()) || (!status.equals("unreportable") && reader.readLine()==null))
                    throw new IOException("Missing "+op+" observations or unexpected header in "+table);
            }
        }
        notes.forEach(x->warnings.add(x.toString()));
        return status;
    }
}
