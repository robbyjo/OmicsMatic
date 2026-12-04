/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class SesameArrayCli {
    static final String HELP = """
            sesame-array --samples samples.tsv --annotations DIR [--r-library DIR] [--rscript Rscript]
                         [--cnv-controls controls.tsv] [--seed 1977] [--timeout 86400]
                         [--qc-success nonmissing|detection] --out NEW_DIR
            sesame-array --qc-table qc.tsv --qc-success nonmissing|detection --out NEW_DIR
            Sample sheet: sample and prefix. Control sheet: target and control, one pair per row.
            Reads mouse MM285 IDATs using SeSAMe 1.12.9 and sesameData 1.12.0.
            The optional QC decision reports all three adverse tails and leaves the beta output intact.
            Missing dependencies skip analysis. See WARNINGS.md for corrective actions.
            """;
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opt=options(args,Set.of("samples","annotations","r-library","rscript","qc-table","qc-success","cnv-controls","seed","timeout","out"));
            boolean qcOnly=opt.containsKey("qc-table");
            if (qcOnly && !Set.of("qc-table","qc-success","out").containsAll(opt.keySet()))
                throw new IOException("Use only --qc-table, --qc-success and --out for existing QC data");
            if (qcOnly) required(opt,"qc-success"); else { required(opt,"samples"); required(opt,"annotations"); }
            if (opt.containsKey("qc-success") && !Set.of("nonmissing","detection").contains(opt.get("qc-success")))
                throw new IOException("Choose nonmissing or detection for --qc-success");
            if (opt.containsKey("seed") && !opt.containsKey("cnv-controls")) throw new IOException("--seed requires --cnv-controls");
            int[] status={0};
            externalTransaction(opt,"sesame-array",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                var hashes=new LinkedHashMap<Path,String>();
                var warnings=new ArrayList<String>();
                try {
                    Path results=Files.createDirectory(work.resolve("results"));
                    Path qc;
                    if (qcOnly) qc=track(Path.of(opt.get("qc-table")),hashes);
                    else {
                        fit(opt,dir,work,results,hashes,warnings);
                        qc=results.resolve("qc.tsv");
                    }
                    if (opt.containsKey("qc-success")) {
                        int unknown=SesameCohortQc.evaluate(qc,opt.get("qc-success"),results.resolve("decisions.tsv"));
                        if (unknown>0) warnings.add(unknown+" samples have incomplete QC metrics. Review unassessable calls before excluding any samples.");
                    }
                    RegenieRuntime.verify(hashes);
                    var tracked=new LinkedHashMap<String,String>();
                    hashes.forEach((k,v)->tracked.put(k.toString(),v));
                    manifest.put("input_sha256",tracked);
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warning");
                    Files.move(results,dir.resolve("results"));
                } catch (Exception e) {
                    status[0]=e instanceof Unavailable ? 3 : 2;
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    warnings.add((status[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage());
                } finally {
                    try (var paths=Files.walk(work)) {
                        for (Path path:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
                    }
                    if (!warnings.isEmpty()) {
                        String message="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",warnings)+"\n";
                        err.print(message); Files.writeString(dir.resolve("WARNINGS.md"),message);
                    }
                }
            });
            if (status[0]==0) out.println("SeSAMe results written to "+opt.get("out"));
            return status[0];
        } catch (Exception e) { err.println("ERROR. "+e.getMessage()+"\nSee sesame-array --help."); return 2; }
    }

    private static void fit(Map<String,String> opt, Path dir, Path work, Path results, Map<Path,String> inputs,
                            List<String> warnings) throws Exception {
        Path refs=Path.of(opt.get("annotations")).toAbsolutePath();
        try (var stream=SesameArrayCli.class.getResourceAsStream("sesame-resources.sha256")) {
            if (stream==null) throw new IOException("Packaged MM285 checksums missing");
            for (String row:new String(stream.readAllBytes(),StandardCharsets.UTF_8).strip().split("\\R")) {
                String[] f=row.split("  ");
                Path file=refs.resolve(f[1]);
                if (!Files.isRegularFile(file) || !inputs.get(track(file,inputs)).equals(f[0]))
                    throw new Unavailable("Restore the verified mm285-resources bundle and pass its directory with --annotations. Check "+f[1]);
            }
        }
        Path sheet=track(Path.of(opt.get("samples")),inputs);
        Path normalized=work.resolve("samples.tsv");
        Set<String> ids=new HashSet<>(); Set<Path> seenChannels=new HashSet<>();
        try (var writer=Files.newBufferedWriter(normalized)) {
            writer.write("sample\tprefix\n");
            for (String[] row:readPairs(sheet,"sample\tprefix")) {
                if (!ids.add(row[0])) throw new IOException("Duplicate sample "+row[0]);
                Path prefix=sheet.getParent().resolve(row[1]).normalize();
                for (String channel:List.of("_Grn.idat","_Red.idat")) {
                    Path plain=Path.of(prefix+channel),gz=Path.of(prefix+channel+".gz");
                    if (Files.isRegularFile(plain)==Files.isRegularFile(gz)) throw new IOException("Supply exactly one plain or gzipped "+channel+" for "+row[0]);
                    if (!seenChannels.add(track(Files.isRegularFile(plain)?plain:gz,inputs))) throw new IOException("Duplicate channel file for "+row[0]);
                }
                writer.write(row[0]+"\t"+prefix+"\n");
            }
        }
        String controls="";
        if (opt.containsKey("cnv-controls")) {
            Path path=track(Path.of(opt.get("cnv-controls")),inputs);
            Set<List<String>> seen=new HashSet<>();
            for (String[] pair:readPairs(path,"target\tcontrol"))
                if (!ids.containsAll(List.of(pair)) || pair[0].equals(pair[1]) || !seen.add(List.of(pair)))
                    throw new IOException("Control pairs require distinct known samples and unique target/control combinations");
            controls=path.toString();
            warnings.add("CN segmentation uses the specified normal samples. Verify sex, tissue and FFPE status when interpreting the segments.");
        }
        Path script=work.resolve("workflow.R");
        try (var stream=SesameArrayCli.class.getResourceAsStream("sesame-array.R")) {
            if (stream==null) throw new IOException("Packaged SeSAMe workflow missing");
            Files.copy(stream,script);
        }
        String lib=opt.containsKey("r-library")?Path.of(opt.get("r-library")).toAbsolutePath().toString():"";
        if (!lib.isEmpty() && !Files.isDirectory(Path.of(lib))) throw new Unavailable("Supply the installed R package directory with --r-library.");
        int seed=integer(opt,"seed",1977,0,Integer.MAX_VALUE);
        int timeout=integer(opt,"timeout",86400,1,604800);
        var cmd=List.of(executable(opt.getOrDefault("rscript","Rscript")),"--vanilla",script.toString(),lib,refs.toString(),
                        normalized.toString(),results.toString(),controls,Integer.toString(seed));
        Path log=dir.resolve("R.log");
        Process process;
        try { process=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException e) { throw new Unavailable("Install R with SeSAMe 1.12.9 and sesameData 1.12.0, then set --rscript and --r-library."); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("R exceeded --timeout. Inspect R.log and adjust the limit.");
            if (process.exitValue()==3) throw new Unavailable("Check R.log for the missing package/version and install it in --r-library.");
            if (process.exitValue()!=0) throw new IOException("R exited with code "+process.exitValue()+". Inspect R.log and the supplied IDAT pairs.");
        } finally {
            if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); process.waitFor(); }
        }
        try (var lines=Files.lines(log)) {
            if (lines.anyMatch(line->line.toLowerCase(Locale.ROOT).contains("warning")))
                warnings.add("R emitted warnings. Read R.log for the original package messages.");
        }
    }

    private static List<String[]> readPairs(Path file,String header) throws IOException {
        List<String[]> rows=new ArrayList<>();
        try(var reader=Files.newBufferedReader(file)) {
            if (!header.equals(reader.readLine())) throw new IOException("Expected columns "+header+" in "+file);
            String line;
            while ((line=reader.readLine())!=null) {
                String[] pair=line.split("\\t",-1);
                if (pair.length!=2 || pair[0].isBlank() || pair[1].isBlank()) throw new IOException("Invalid two-column row in "+file);
                rows.add(pair);
            }
        }
        if (rows.isEmpty()) throw new IOException("Empty sample or control sheet");
        return rows;
    }

    private static Path track(Path file,Map<Path,String> inputs) throws IOException {
        Path real=file.toRealPath();
        if (!Files.isRegularFile(real)) throw new IOException("Missing input file "+file);
        inputs.put(real,hash(real));
        return real;
    }
}
