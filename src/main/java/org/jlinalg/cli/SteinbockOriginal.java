/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs a selected operation of steinbock 0.16.3 and checks the original outputs. */
final class SteinbockOriginal {
    static final String HELP = """
            steinbock original --operation preprocess|mesmer|intensities|regionprops|neighbors --out NEW
              [--raw DIR] [--images DIR] [--masks DIR] [--panel CSV] [--model PATH]
              [--python EXECUTABLE] [--edition 0.16.3|0.16.4] [--timeout-seconds N]
            preprocess: --raw DIR [--panel CSV] [--hpf DELTA]; raw MCD and IMC TXT files
            mesmer: --images DIR --panel CSV --model PATH [--pixel-size MICRONS] [--type whole-cell|nuclear]
            intensities: --images DIR --masks DIR --panel CSV [--aggregation mean|median|sum|min|max|std|var]
            regionprops: --images DIR --masks DIR [--properties area,centroid,...]
            neighbors: --masks DIR --neighbor-type centroids|borders|expansion [--dmax N] [--kmax N] [--metric NAME]
            Use a Python environment containing the selected steinbock edition and the extras required by the operation.
            Missing inputs, optional dependencies or a supplied Mesmer model produce SKIP3.
            """;
    private static final Map<String,Set<String>> MODE_OPTIONS = Map.of(
            "preprocess",Set.of("raw","panel","hpf"),
            "mesmer",Set.of("images","panel","model","pixel-size","type"),
            "intensities",Set.of("images","masks","panel","aggregation"),
            "regionprops",Set.of("images","masks","properties"),
            "neighbors",Set.of("masks","neighbor-type","dmax","kmax","metric"));
    private static final Map<String,List<String>> REQUIRED = Map.of(
            "preprocess",List.of("raw"), "mesmer",List.of("images","panel","model"),
            "intensities",List.of("images","masks","panel"),"regionprops",List.of("images","masks"),
            "neighbors",List.of("masks"));
    private static final Set<String> FILE_OPTIONS = Set.of("raw","images","masks","panel","model");
    private static final Set<String> SHARED = Set.of("operation","out","python","timeout-seconds","edition");
    private static final Set<String> OPTIONS = Set.of("operation","out","python","timeout-seconds","edition","raw","images",
            "masks","panel","model","hpf","pixel-size","type","aggregation","properties","neighbor-type","dmax","kmax","metric");

    private SteinbockOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("steinbock","original",opts,out,err,
                    (dir,manifest,warnings)->execute(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See steinbock original --help.");
            return 2;
        }
    }

    static List<String> arguments(Map<String,String> opts) throws IOException {
        String mode=FollowupSupport.required(opts,"operation");
        String edition=opts.getOrDefault("edition","0.16.3");
        if (!Set.of("0.16.3","0.16.4").contains(edition)) throw new IllegalArgumentException("--edition must be 0.16.3 or 0.16.4");
        if (!MODE_OPTIONS.containsKey(mode)) throw new IllegalArgumentException("Unknown --operation "+mode);
        for (String key:opts.keySet())
            if (!SHARED.contains(key) && !MODE_OPTIONS.get(mode).contains(key))
                throw new IllegalArgumentException("--"+key+" does not apply to "+mode);
        for (String key:REQUIRED.get(mode)) if (!opts.containsKey(key))
            throw new NoSuchFileException("Supply --"+key+" for "+mode);
        if (mode.equals("neighbors")) FollowupSupport.required(opts,"neighbor-type");
        var args=new ArrayList<String>();
        args.add("--operation"); args.add(mode);
        args.add("--edition"); args.add(edition);
        for (var e:opts.entrySet()) {
            String key=e.getKey(),value=e.getValue();
            if (SHARED.contains(key)) continue;
            if (FILE_OPTIONS.contains(key)) {
                Path path=Path.of(value).toAbsolutePath().normalize();
                boolean present=switch(key) {
                    case "panel" -> Files.isRegularFile(path);
                    case "model" -> Files.isRegularFile(path) || Files.isDirectory(path);
                    default -> Files.isDirectory(path);
                };
                if (!present) throw new NoSuchFileException("Provide --"+key+" at "+path);
                value=path.toString();
            }
            args.add("--"+key); args.add(value);
        }
        return args;
    }

    private static void execute(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        List<String> args=arguments(opts);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",1800,1,86400);
        String python=opts.getOrDefault("python",System.getenv().getOrDefault("STEINBOCK_PYTHON","python3"));
        if (python.contains("/") || python.contains("\\")) python=Path.of(python).toAbsolutePath().normalize().toString();
        Path worker=dir.resolve("original.py"),log=dir.resolve("original.log");
        try (var source=SteinbockOriginal.class.getResourceAsStream("/org/jlinalg/cli/steinbock/original.py")) {
            if (source==null) throw new IOException("Reinstall OmicsMatic with its steinbock worker");
            Files.copy(source,worker);
        }
        List<String> command=new ArrayList<>(List.of(python,"-B",worker.toString()));
        command.addAll(args);
        try {
            Process proc;
            try {proc=new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
            catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Python could not start. Set --python to a steinbock 0.16.3 environment");}
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("steinbock timed out. Increase --timeout-seconds");
            } finally {
                if (proc.isAlive()) {OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly); proc.destroyForcibly();}
            }
            if (proc.exitValue()!=0) {
                String message;
                try (var stream=Files.lines(log)) {message=stream.filter(s -> !s.isBlank()).reduce((a,b)->b).orElse("See original.log");}
                if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(message);
                throw new IOException("steinbock failed: "+message);
            }
        } finally {Files.deleteIfExists(worker);}
        var runtime=verify(dir,opts.get("operation"),opts.getOrDefault("edition","0.16.3"));
        manifest.put("original_runtime",runtime);
        warnings.add("Original steinbock "+runtime.get("steinbock")+" wrote "+runtime.get("files")+" verified data files. See original.log for the upstream messages.");
    }

    static Map<String,String> verify(Path dir,String mode,String edition) throws IOException {
        var fields=new LinkedHashMap<String,String>();
        Path receipt=dir.resolve("runtime.tsv");
        if (!Files.isRegularFile(receipt)) throw new IOException("Missing steinbock runtime.tsv");
        try (var reader=Files.newBufferedReader(receipt,StandardCharsets.UTF_8)) {
            if (!"key\tvalue".equals(reader.readLine())) throw new IOException("Invalid steinbock runtime header");
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || fields.putIfAbsent(f[0],f[1])!=null) throw new IOException("Invalid steinbock runtime row");
            }
        }
        if (!edition.equals(fields.get("steinbock")) || !mode.equals(fields.get("operation")))
            throw new IOException("Wrong steinbock operation or edition");
        int count;
        try {count=Integer.parseInt(fields.get("files"));} catch (NumberFormatException e) {throw new IOException("Invalid original output count");}
        if (count<=0) throw new IOException("No original steinbock outputs");
        Path outputs=dir.resolve("outputs.tsv");
        if (!Files.isRegularFile(outputs)) throw new IOException("Missing steinbock output list");
        var seen=new java.util.HashSet<String>();
        try (var reader=Files.newBufferedReader(outputs,StandardCharsets.UTF_8)) {
            if (!"file\tsha256".equals(reader.readLine())) throw new IOException("Invalid steinbock output list header");
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || !seen.add(f[0])) throw new IOException("Invalid or duplicate steinbock output");
                Path selected=dir.resolve(f[0]).normalize();
                if (!selected.startsWith(dir.resolve("data")) || !Files.isRegularFile(selected) || !FollowupSupport.hash(selected).equals(f[1]))
                    throw new IOException("Missing or changed original steinbock output: "+f[0]);
            }
        }
        if (seen.size()!=count) throw new IOException("Incomplete original steinbock output list");
        return fields;
    }
}
