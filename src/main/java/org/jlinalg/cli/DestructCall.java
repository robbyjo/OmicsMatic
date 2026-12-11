/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** A single upstream invocation jointly calls the libraries in sample-sheet order. */
final class DestructCall {
    private DestructCall() { }
    static final String HELP = """
            destruct call --samples libraries.tsv --reference DESTRUCT_REFERENCE_DIR --out NEW
              [--executable /path/to/destruct] [--caller-config ORIGINAL_CONFIG.py] [--max-jobs N] [--timeout-seconds N]
            libraries.tsv has tab-separated library and bam columns. Relative BAM paths resolve from the sheet.
            Uses the original DeStruct local workflow; private installations can set DESTRUCT_EXECUTABLE.
            The upstream program executes the supplied Python configuration. Use a trusted, assembly-matched file.
            Produces breakpoints.tsv, libraries.tsv, reads.tsv, original.log and a manifest. The read table is headerless.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(args,Set.of("samples","reference","out","executable","caller-config","max-jobs","timeout-seconds"));
            return VariantScoreAnalysis.execute("DeStruct","call",opts,out,err,(work,manifest,warnings)->call(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See destruct call --help.");
            return 2;
        }
    }

    private static Path executable(Map<String,String> opts) throws IOException {
        String name=opts.getOrDefault("executable",System.getenv().getOrDefault("DESTRUCT_EXECUTABLE","destruct"));
        Path direct=Path.of(name);
        if (Files.isRegularFile(direct)) return direct.toRealPath();
        if (direct.getNameCount()==1 && !direct.isAbsolute()) {
            for (String parent:System.getenv().getOrDefault("PATH","").split(java.util.regex.Pattern.quote(File.pathSeparator))) {
                if (parent.isBlank()) continue;
                Path candidate=Path.of(parent,name);
                if (Files.isExecutable(candidate) && Files.isRegularFile(candidate)) return candidate.toAbsolutePath().normalize();
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install the DeStruct command and dependencies, then set --executable or DESTRUCT_EXECUTABLE");
    }

    private static LinkedHashMap<String,Path> libraries(Path sheet) throws IOException {
        var result=new LinkedHashMap<String,Path>();
        var paths=new HashSet<Path>();
        try (var table=new GwasE2gTsv(sheet,"library","bam")) {
            while (table.next()) {
                String library=table.get("library"), name=table.get("bam");
                if (library.isBlank() || library.startsWith("-") || library.contains("/") || library.contains("\\") || library.equals(".") || library.equals(".."))
                    throw new IOException("Invalid library name on line "+table.line());
                if (name.isBlank()) throw new IOException("Missing BAM path on line "+table.line());
                Path path=sheet.getParent().resolve(name).toRealPath();
                if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the aligned BAM for "+library);
                if (result.putIfAbsent(library,path)!=null) throw new IOException("Repeated library "+library);
                if (!paths.add(path)) throw new IOException("The same BAM was listed more than once: "+path);
            }
        }
        if (result.isEmpty()) throw new IOException("Sample sheet contains no libraries");
        return result;
    }

    private static void call(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path sheet=Path.of(FollowupSupport.required(opts,"samples")).toAbsolutePath().normalize();
        var libraries=libraries(sheet);
        Path reference=Path.of(FollowupSupport.required(opts,"reference")).toAbsolutePath().normalize();
        if (!Files.isDirectory(reference)) throw new VariantScoreAnalysis.Unavailable("Prepare or restore the matched DeStruct reference directory: "+reference);
        Path tool=executable(opts);
        Path root=work.getParent();
        Path scratch=Files.createDirectory(work.resolve("pipeline"));
        int jobs=FollowupSupport.integer(opts,"max-jobs",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var command=new ArrayList<>(List.of(tool.toString(),"run",reference.toString(),work.resolve("breakpoints.tsv").toString(),
                work.resolve("libraries.tsv").toString(),work.resolve("reads.tsv").toString(),"--bam_files"));
        for (var bam:libraries.values()) command.add(bam.toString());
        command.add("--lib_ids"); command.addAll(libraries.keySet());
        command.addAll(List.of("--tmpdir",scratch.resolve("tmp").toString(),"--pipelinedir",scratch.resolve("state").toString(),"--submit","local","--maxjobs",Integer.toString(jobs)));
        if (opts.containsKey("caller-config")) {
            Path config=Path.of(opts.get("caller-config")).toRealPath();
            command.addAll(List.of("--config",config.toString())); manifest.put("config_sha256",FollowupSupport.hash(config));
        }
        var bams=new LinkedHashMap<String,String>();
        for (var entry:libraries.entrySet()) bams.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        manifest.put("library_bam_sha256",bams); manifest.put("executable_sha256",FollowupSupport.hash(tool));
        manifest.put("arguments",command);
        Path log=root.resolve("original.log");
        var pb=new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().put("PATH",tool.getParent()+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        Process process=pb.start();
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("DeStruct exceeded "+timeout+" seconds. Inspect original.log");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        manifest.put("upstream_exit_code",process.exitValue());
        if (process.exitValue()!=0) throw new IOException("Original DeStruct exited "+process.exitValue()+". Inspect original.log for the failed pipeline step");
        validate(work,libraries.keySet(),manifest,warnings);
        try (var messages=Files.lines(log)) {
            long n=messages.filter(line->line.toUpperCase(Locale.ROOT).contains("WARNING")).count();
            manifest.put("upstream_warning_lines",n);
            if (n>0) warnings.add("The original run logged "+n+" warning lines. Inspect original.log before interpreting breakpoints.tsv.");
        }
        FollowupSupport.removeTree(scratch);
    }

    static void validate(Path work, Set<String> names, Map<String,Object> manifest, List<String> warnings) throws IOException {
        for (String file:List.of("breakpoints.tsv","libraries.tsv","reads.tsv"))
            if (!Files.isRegularFile(work.resolve(file))) throw new IOException("DeStruct did not produce "+file+". Inspect original.log");
        var ids=new HashSet<String>();
        try (var rows=new GwasE2gTsv(work.resolve("breakpoints.tsv"),"prediction_id","chromosome_1","position_1","chromosome_2","position_2","type","num_reads")) {
            while (rows.next()) {
                String id=rows.get("prediction_id");
                if (id.isBlank() || !ids.add(id)) throw new IOException("Empty or duplicate original prediction_id on row "+rows.line());
            }
        }
        long libraryRows=0;
        try (var rows=new GwasE2gTsv(work.resolve("libraries.tsv"),"prediction_id","library","num_reads","num_unique_reads")) {
            while (rows.next()) {
                if (!ids.contains(rows.get("prediction_id")) || !names.contains(rows.get("library")))
                    throw new IOException("Unexpected prediction or library in original library table on row "+rows.line());
                libraryRows++;
            }
        }
        long readRows=0;
        try (var reader=Files.newBufferedReader(work.resolve("reads.tsv"))) {
            String line;
            while ((line=reader.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=8 || !Set.of("1","2").contains(f[3]) || !Set.of("True","False").contains(f[7]))
                    throw new IOException("Invalid eight-field upstream read record on line "+(readRows+1));
                readRows++;
            }
        }
        manifest.put("predictions",ids.size()); manifest.put("library_rows",libraryRows); manifest.put("read_end_rows",readRows);
        if (ids.isEmpty()) warnings.add("The original caller returned zero breakpoint predictions. Inspect the library coverage and original.log.");
    }
}
