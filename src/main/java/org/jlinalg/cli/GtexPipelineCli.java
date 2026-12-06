/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Normal entry points for the Broad RNA-seq aggregation and QTL phenotype preparation scripts. */
final class GtexPipelineCli {
    private GtexPipelineCli() {}
    static final String HELP = """
        gtex-pipeline aggregate-rsem | aggregate-rsem-original --rsem-list FILE --columns expected_count,TPM,FPKM
            [--prefix gtex --chunk-size 500 --parquet false] --out NEW
        gtex-pipeline prepare-expression | prepare-expression-original --tpm GCT_OR_PARQUET --counts GCT_OR_PARQUET
            --gtf FILE --sample-to-participant TSV [--sample-ids FILE --chrs FILE --convert-tpm false]
            [--tpm-threshold 0.1 --count-threshold 6 --sample-frac-threshold 0.2 --normalization-method tmm|qn]
            [--prefix gtex --parquet false] --out NEW
        Aggregation accepts gene or isoform files, one path per line, and also supports the isoform IsoPct column.
        Preparation writes indexed BGZF BED or Parquet. Supply a headerless sample-to-participant mapping.
        Original routes use --python FILE, GTEX_PIPELINE_PYTHON or python on PATH, and optional --timeout-seconds N.
        Install pandas, NumPy and PyTables for original aggregation. Original preparation uses pyQTL 0.1.10
        and SciPy, plus bgzip/tabix for BED. Original Parquet I/O requires pyarrow. See the workflow guide.
        """;
    private static final Set<String> AGG = Set.of("rsem-list","columns","chunk-size");
    private static final List<String> INPUTS = List.of("tpm","counts","gtf","sample-to-participant","sample-ids","chrs");
    private static final Map<String,String> SCRIPTS = Map.of("aggregate_rsem_results.py","a457d4dd2b5d3e459902a0b27e7b4a0534ba6e540c778f373995cdf17e824e67",
            "eqtl_prepare_expression.py","38ae4fadb2c1b10d8ea9ee0f878c77ff99e5efe0cc3d626ee6e5c082a22c3f65");
    static String prefix(Map<String,String> opts) {
        String prefix = opts.getOrDefault("prefix","gtex");
        if (prefix.isBlank() || prefix.contains("/") || prefix.contains("\\") || prefix.equals(".") || prefix.equals(".."))
            throw new IllegalArgumentException("--prefix must be a filename prefix");
        return prefix;
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String reason) { super(reason); }
    }

    private static Path input(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    private static void digest(Map<String,String> hashes, Path file) throws IOException {
        if (!Files.exists(file)) throw new NoSuchFileException(file.toString());
        if (!Files.isRegularFile(file)) throw new IOException("Expected a regular input file: "+file);
        if (!hashes.containsKey(file.toString())) hashes.put(file.toString(),FollowupSupport.hash(file));
    }

    private static Map<String,String> inputs(Map<String,String> opts, GtexAggregate.Plan aggregation) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        if (aggregation != null) {
            digest(hashes,input(opts,"rsem-list"));
            for (var file : aggregation.files()) digest(hashes,file);
        } else {
            for (String key : INPUTS) if (opts.containsKey(key) || !Set.of("sample-ids","chrs").contains(key))
                digest(hashes,input(opts,key));
        }
        return hashes;
    }

    private static final String PROBE = """
        import importlib.metadata as md, json, shutil, sys
        try:
            import pandas, numpy
            if sys.argv[1]=='agg':
                import tables
                packages=['pandas','numpy','tables']
            else:
                import qtl.io, qtl.norm, scipy
                packages=['pandas','numpy','scipy','qtl']
                if md.version('qtl')!='0.1.10': raise RuntimeError('Install qtl==0.1.10.')
                if sys.argv[2]=='bed':
                    for name in ['bgzip','tabix']:
                        if not shutil.which(name): raise RuntimeError('Install '+name+' on PATH.')
            if sys.argv[3]=='parquet':
                import pyarrow
                packages+=['pyarrow']
            print(json.dumps({x:md.version(x) for x in packages}))
        except (ImportError,RuntimeError,md.PackageNotFoundError) as error:
            print(str(error),file=sys.stderr)
            sys.exit(3)
        """;

    private static String tail(Path path) throws IOException {
        try (var f = new RandomAccessFile(path.toFile(),"r")) {
            long size = f.length();
            byte[] data = new byte[(int)Math.min(2048,size)];
            f.seek(size-data.length); f.readFully(data);
            return new String(data,java.nio.charset.StandardCharsets.UTF_8).strip();
        }
    }

    private static int invoke(List<String> cmd, Path cwd, Path stdout, Path stderr, int seconds) throws Exception {
        var pb = new ProcessBuilder(cmd).directory(cwd.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
        pb.environment().put("PYTHONDONTWRITEBYTECODE","1");
        Path exe = Path.of(cmd.get(0));
        if (exe.isAbsolute()) pb.environment().put("PATH",exe.getParent()+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        Process child;
        try { child = pb.start(); }
        catch (IOException e) { throw new Unavailable("Cannot start Python. Set --python or GTEX_PIPELINE_PYTHON to the prepared interpreter. "+e.getMessage()); }
        try {
            child.getOutputStream().close();
            if (seconds>0 && !child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("Original process exceeded its time limit. Inspect its log or increase --timeout-seconds.");
            return child.waitFor();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
    }

    private static List<String> original(Map<String,String> opts, GtexAggregate.Plan plan, Path scratch,
                                 Path products, Path stage, Map<String,Object> info) throws Exception {
        boolean aggregate = plan != null;
        boolean parquet = FollowupSupport.bool(opts,"parquet",false);
        String python = FollowupSupport.executable(opts.getOrDefault("python",System.getenv().getOrDefault("GTEX_PIPELINE_PYTHON","python")));
        int timeout = opts.containsKey("timeout-seconds") ? FollowupSupport.integer(opts,"timeout-seconds",1,1,Integer.MAX_VALUE) : 0;
        boolean needsArrow = parquet || !aggregate && (input(opts,"tpm").toString().endsWith(".parquet") || input(opts,"counts").toString().endsWith(".parquet"));
        Path envOut = stage.resolve("python-runtime.json"), envErr = stage.resolve("python-runtime.stderr");
        int rc = invoke(List.of(python,"-c",PROBE,aggregate?"agg":"prep",parquet?"pq":"bed",needsArrow?"parquet":"text"),
                products,envOut,envErr,timeout>0?timeout:90);
        if (rc != 0) throw new Unavailable("Python runtime check failed. "+tail(envErr)+" See gtex-pipeline --help for the required packages.");

        String name = aggregate ? "aggregate_rsem_results.py" : "eqtl_prepare_expression.py";
        Path script = scratch.resolve(name);
        try (var in = GtexPipelineCli.class.getResourceAsStream("/org/jlinalg/omics/gtex-pipeline/"+name)) {
            if (in==null) throw new IOException("Rebuild the package with the original Broad script "+name);
            Files.copy(in,script);
        }
        String sha = FollowupSupport.hash(script);
        if (!sha.equals(SCRIPTS.get(name))) throw new IOException("Packaged original script checksum differs: "+name);
        info.put("upstream_script_sha256",sha);
        var args = new ArrayList<>(List.of(python,script.toString()));
        // Fixed internal prefix keeps arbitrary user paths out of pyQTL's bgzip shell command.
        String internal = "omicsmatic_result";
        if (aggregate) {
            Path list = scratch.resolve("inputs.txt");
            Files.write(list,plan.files().stream().map(Path::toString).toList());
            args.add(list.toString()); args.addAll(plan.metrics()); args.add(internal);
            args.addAll(List.of("--chunk_size",Integer.toString(plan.chunkSize())));
        } else {
            for (String key : INPUTS.subList(0,4)) args.add(input(opts,key).toString());
            args.add(internal);
            for (String key : List.of("sample-ids","chrs","tpm-threshold","count-threshold","sample-frac-threshold","normalization-method")) {
                if (opts.containsKey(key)) {
                    args.add("--"+key.replace('-','_'));
                    args.add(INPUTS.contains(key)?input(opts,key).toString():opts.get(key));
                }
            }
            if (FollowupSupport.bool(opts,"convert-tpm",false)) args.add("--convert_tpm");
        }
        args.addAll(List.of("-o","."));
        if (parquet) args.add("--parquet");
        info.put("upstream_command",args);
        Path stdout=stage.resolve("python-stdout.log"), stderr=stage.resolve("python-stderr.log");
        rc=invoke(args,products,stdout,stderr,timeout);
        if (rc!=0) throw new IOException("Original Broad program exited "+rc+". "+tail(stderr));
        var expected=new ArrayList<String>();
        String prefix=prefix(opts);
        if (aggregate) for (String metric : plan.metrics()) expected.add(plan.basename(metric).substring(prefix.length()));
        else if (parquet) expected.add(".expression.bed.parquet");
        else expected.addAll(List.of(".expression.bed.gz",".expression.bed.gz.tbi"));
        for (String suffix : expected) {
            Path from=products.resolve(internal+suffix);
            if (!Files.isRegularFile(from) || Files.size(from)==0) throw new IOException("Original output missing or incomplete: "+suffix);
            Path to=products.resolve(prefix+suffix);
            if (!from.equals(to)) Files.move(from,to);
        }
        var warnings = new ArrayList<String>();
        try (var lines=Files.lines(stderr)) {
            if (lines.anyMatch(line -> line.contains("RuntimeWarning:")))
                warnings.add("The original numerical runtime issued a warning. Inspect python-stderr.log and check for missing phenotypes or undefined normalization factors.");
        }
        if (!aggregate) try (var lines=Files.lines(stdout)) {
            if (lines.anyMatch(line -> line.strip().equals("* 0 genes remain after selecting chromosomes")))
                warnings.add("No genes survived expression filtering and chromosome selection. Check annotation gene IDs and the expression thresholds.");
        }
        return warnings;
    }

    private static void delete(Path dir) throws IOException {
        try (var paths=Files.walk(dir)) {
            for (Path path : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
        }
    }

    static int run(String[] args, PrintStream stdout, PrintStream stderr) {
        if (args.length==0 || args.length==1 && Set.of("-h","help","--help").contains(args[0])) {stdout.print(HELP);return 0;}
        try {
            String op=args[0];
            if (!Set.of("aggregate-rsem","aggregate-rsem-original","prepare-expression","prepare-expression-original").contains(op))
                throw new IllegalArgumentException("Unknown GTEx pipeline operation "+op);
            boolean aggregate=op.startsWith("aggregate"), external=op.endsWith("-original");
            Set<String> keys=new HashSet<>(aggregate?AGG:INPUTS);
            if (!aggregate) keys.addAll(Set.of("convert-tpm","count-threshold","tpm-threshold","sample-frac-threshold","normalization-method"));
            keys.addAll(Set.of("out","prefix","parquet"));
            if (external) keys.addAll(Set.of("python","timeout-seconds"));
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"gtex-pipeline-"+op,(stage,info)->{
                Path scratch=Files.createDirectory(stage.resolve("scratch"));
                Path products=Files.createDirectory(stage.resolve("products"));
                List<Path> promoted=new ArrayList<>();
                var messages=new ArrayList<String>();
                try {
                    prefix(opts);
                    GtexAggregate.Plan plan=aggregate?GtexAggregate.plan(opts):null;
                    var before=inputs(opts,plan);
                    info.put("scientific_input_sha256",before);
                    if (external) messages.addAll(original(opts,plan,scratch,products,stage,info));
                    else {
                        var stats=aggregate?GtexAggregate.write(plan,products,scratch):GtexPrepareExpression.write(opts,products);
                        info.put("analysis",stats);
                        if (stats.get("warnings") instanceof List<?> warnings)
                            for (Object warning : warnings) messages.add(warning.toString());
                    }
                    GtexAggregate.Plan afterPlan=aggregate?GtexAggregate.plan(opts):null;
                    if (!Objects.equals(plan,afterPlan) || !before.equals(inputs(opts,afterPlan)))
                        throw new IOException("An input changed during analysis");
                    try (var files=Files.list(products)) {
                        for (Path file:files.toList()) { Path to=stage.resolve(file.getFileName()); Files.move(file,to); promoted.add(to); }
                    }
                } catch (Unavailable | NoSuchFileException missing) {
                    code[0]=3;messages.add("SKIP3. "+missing.getMessage()+". Supply the input or install the runtime and retry in a fresh output directory.");
                } catch (Exception e) {
                    code[0]=2;messages.add("FAIL2. "+e.getMessage()+". Check identifiers, file formats, thresholds and original logs. Retry in a fresh output directory.");
                } finally {
                    if (code[0]!=0) for (Path file:promoted) Files.deleteIfExists(file);
                    delete(products);delete(scratch);
                }
                String status=switch (code[0]) {case 2 -> "failed";case 3 -> "skipped";default -> messages.isEmpty()?"completed":"completed-with-warnings";};
                info.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!messages.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# GTEx pipeline "+status+"\n\n"+String.join("\n",messages)+"\n");
            });
            Path warning=input(opts,"out").resolve("WARNINGS.md");
            if (Files.exists(warning)) stderr.print(Files.readString(warning));
            if (code[0]==0) stdout.println("Wrote GTEx pipeline results to "+opts.get("out"));
            return code[0];
        } catch (Exception failure) {
            stderr.println("FAIL2. "+failure.getMessage()+". Use gtex-pipeline --help and a fresh output directory.");
            return 2;
        }
    }
}
