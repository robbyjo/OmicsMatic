/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Bridge to the original Python bgen extension used to encode DeepRVAT scores. */
final class BgenWriterOriginal {
    private BgenWriterOriginal() {}
    private static final Set<String> VERSIONS=Set.of("1.6.1","1.6.3","1.11.0");
    private static final String SETUP="Use --python /path/to/python or BGEN_PYTHON. Install a supported release with tools/literature/bgen-python/install_original.py. See docs/literature/bgen-python/ORIGINAL.md.";
    static final String HELP="""
        bgen-writer write-original --samples FILE --variants FILE --probabilities FILE --out NEW
            [--bits 8 --compression zstd|zlib|none --metadata TEXT]
        bgen-writer impairment-original --scores FILE --genes FILE --out NEW
            Encodes A/A, A/C, C/C probabilities (score,0,1-score), 16 bits, zstd.
        bgen-writer read-original --bgen FILE --out NEW [--oxford-sample FILE]
            [--start-variant 0 --max-variants N]  # zero-based start, in file order
        Each accepts --python PATH, --require-version 1.6.1|1.6.3|1.11.0 and --timeout-seconds N.
        Original reads export samples.tsv, variants.tsv, probabilities.tsv and header.json.
        Version 1.11.0 can read files with embedded free-data metadata. See ORIGINAL.md for schemas.
        """;
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);return 0;
        }
        try {
            var options=new HashSet<>(Set.of("out","python","require-version","timeout-seconds"));
            var inputs=switch(op) {
                case "write-original" -> List.of("samples","variants","probabilities");
                case "impairment-original" -> List.of("scores","genes");
                case "read-original" -> List.of("bgen");
                default -> throw new IllegalArgumentException("Unknown original operation "+op);
            };
            options.addAll(inputs);
            if(op.equals("write-original"))options.addAll(List.of("bits","compression","metadata"));
            if(op.equals("read-original"))options.addAll(List.of("oxford-sample","start-variant","max-variants"));
            var opts=FollowupSupport.options(args,options);
            return VariantScoreAnalysis.execute("bgen-writer",op,opts,out,err,(dir,manifest,warnings)->{
                String python=opts.getOrDefault("python",System.getenv().getOrDefault("BGEN_PYTHON","python3"));
                if(python.contains("/") || python.contains("\\"))python=Path.of(python).toAbsolutePath().normalize().toString();
                int seconds=FollowupSupport.integer(opts,"timeout-seconds",3600,1,86400);
                Path driver=dir.resolve("original.py");
                try(var in=BgenWriterOriginal.class.getResourceAsStream("/org/jlinalg/cli/bgenwriter/original.py")) {
                    if(in==null)throw new IOException("Packaged original BGEN bridge is missing");
                    Files.copy(in,driver);
                }
                var cmd=new ArrayList<>(List.of(python,"-I","-B",driver.toAbsolutePath().toString(),op));
                var files=new ArrayList<>(inputs);
                if(opts.containsKey("oxford-sample"))files.add("oxford-sample");
                var hashes=new LinkedHashMap<Path,String>();
                for(String key:files) {
                    var file=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
                    if(!Files.isRegularFile(file))throw new VariantScoreAnalysis.Unavailable("Input file unavailable: "+file);
                    hashes.put(file,FollowupSupport.hash(file));add(cmd,key,file.toString());
                }
                if(opts.containsKey("require-version")) {
                    String version=opts.get("require-version");
                    if(!VERSIONS.contains(version))throw new IllegalArgumentException("Supported upstream versions: "+VERSIONS);
                    add(cmd,"require-version",version);
                }
                if(op.equals("write-original")) {
                    add(cmd,"bits",Integer.toString(FollowupSupport.integer(opts,"bits",8,1,32)));
                    String compression=opts.getOrDefault("compression","zstd");
                    if(!Set.of("none","zlib","zstd").contains(compression))throw new IllegalArgumentException("Choose none, zlib or zstd for --compression");
                    add(cmd,"compression",compression);
                    if(opts.containsKey("metadata"))add(cmd,"metadata",opts.get("metadata"));
                }
                if(op.equals("read-original")) {
                    add(cmd,"start-variant",Integer.toString(FollowupSupport.integer(opts,"start-variant",0,0,Integer.MAX_VALUE)));
                    if(opts.containsKey("max-variants"))add(cmd,"max-variants",Integer.toString(FollowupSupport.integer(opts,"max-variants",1,1,Integer.MAX_VALUE)));
                }
                Path log=dir.resolve("original.log");Process process;
                try {process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
                catch(IOException ex){throw new VariantScoreAnalysis.Unavailable("Unable to start original Python. "+SETUP);}
                try {
                    process.getOutputStream().close();
                    if(!process.waitFor(seconds,TimeUnit.SECONDS))throw new IOException("Original BGEN timed out. Increase --timeout-seconds or reduce the input range");
                } finally {
                    if(process.isAlive()){OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();}
                }
                Files.delete(driver);
                if(process.exitValue()!=0) {
                    String detail;
                    try(var lines=Files.lines(log)){detail=lines.reduce((a,b)->b).orElse("Original Python exited "+process.exitValue());}
                    if(process.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
                    throw new IOException(detail);
                }
                int warningCount=0;
                try(var reader=Files.newBufferedReader(log)) {
                    for(String line;(line=reader.readLine())!=null;) {
                        if(line.startsWith("WARNING:")) {
                            if(warningCount<8)warnings.add(line);
                            warningCount++;
                        }
                    }
                }
                if(warningCount>8)warnings.add("Original bgen logged "+warningCount+" warnings. See original.log for all affected variants.");
                for(var entry:hashes.entrySet())if(!entry.getValue().equals(FollowupSupport.hash(entry.getKey())))throw new IOException("Input changed during original BGEN operation: "+entry.getKey());
                var verified=new LinkedHashMap<String,String>();hashes.forEach((p,h)->verified.put(p.toString(),h));
                manifest.put("input_sha256",verified);
                manifest.put("original_runtime",Files.readAllLines(dir.resolve("runtime.tsv")));
                if(Files.exists(dir.resolve("upstream-warnings.txt")))warnings.addAll(Files.readAllLines(dir.resolve("upstream-warnings.txt")));
            });
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage());return 2;}
    }
    private static void add(List<String> cmd,String key,String value){cmd.add("--"+key);cmd.add(value);}
}
