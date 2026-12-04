/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;
import static org.jlinalg.cli.FollowupSupport.*;

final class MetaboAnalystCli {
    static final String HELP = """
            metaboanalyst --method published --input table.tsv --out NEW_DIR
              Published columns: feature, fc, log2_fc, p. Reports both strict paper cutoffs.
            metaboanalyst --method test --input matrix.tsv --case NAME --control NAME --variance welch|pooled --out NEW_DIR
              First row: feature and sample IDs. Second row: group and sample groups.
              Supply complete normalized abundances. Tests are unpaired and two-sided.
            metaboanalyst --method workflow --input matrix.tsv --case NAME --control NAME --variance welch|pooled
              --source stats_univariates.R --preprocess prepared|quantile|knn-log2-quantile --out NEW_DIR
              Raw workflow: --neighbors features|samples --zero missing|observed
              Optional: --rscript PATH --timeout-minutes N. See docs/metaboanalyst.md.
            """;
    private static final Set<String> BASE = Set.of("method","input","out");
    private static final Set<String> TEST = Set.of("case","control","variance");
    private static final Set<String> WORKFLOW = Set.of("source","rscript","preprocess","neighbors","zero","timeout-minutes");
    private static final Set<String> SOURCE_HASHES = Set.of(
            "d421276512f39aba5274d57f840f9c770710c37d960904cc5b3d38a3cdeb68f4",
            "dcb836aa16e2ada0f00ea9b8a7b92ff67a8761beddb3bd6c2ab48d7d0b3db78a");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = new HashSet<>(BASE); allowed.addAll(TEST); allowed.addAll(WORKFLOW);
            var opts = options(args,allowed);
            String method = required(opts,"method");
            allowed = new HashSet<>(BASE);
            if (!method.equals("published")) {
                if (!Set.of("test","workflow").contains(method)) throw new IOException("Unknown method " + method);
                allowed.addAll(TEST);
                if (required(opts,"case").equals(required(opts,"control"))) throw new IOException("Specify distinct case and control groups.");
                if (!Set.of("pooled","welch").contains(required(opts,"variance"))) throw new IOException("Select pooled or welch variance.");
            }
            if (method.equals("workflow")) allowed.addAll(WORKFLOW);
            if (!allowed.containsAll(opts.keySet())) throw new IOException("Option incompatible with " + method);
            Path input = Path.of(required(opts,"input")).toRealPath();
            int[] status = {0};
            externalTransaction(opts,"metaboanalyst",(dir,manifest) -> {
                var hashes = new LinkedHashMap<Path,String>();
                hashes.put(input,hash(input));
                var notices = new ArrayList<String>();
                Path work = Files.createDirectory(dir.resolve("work"));
                Path results = Files.createDirectory(work.resolve("results"));
                try {
                    switch (method) {
                        case "published" -> published(input,results,notices);
                        case "test" -> test(input,results,opts,notices);
                        case "workflow" -> workflow(input,work,dir,opts,hashes,notices);
                        default -> throw new AssertionError(method);
                    }
                    RegenieRuntime.verify(hashes);
                    Files.move(results,dir.resolve("results"));
                } catch (Exception e) {
                    status[0] = e instanceof Missing ? 3 : 2;
                    notices.add((status[0]==3?"SKIPPED. ":"ERROR. ") + e.getMessage());
                } finally {
                    try (var files=Files.walk(work)) {
                        for (Path p:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                manifest.put("analysis_status",status[0]==3?"skipped":status[0]==2?"failed":"completed");
                manifest.put("verified_inputs",hashes.entrySet().stream().collect(java.util.stream.Collectors.toMap(e->e.getKey().toString(),Map.Entry::getValue)));
                if (!notices.isEmpty()) {
                    String message = "WARNINGS AND REQUIRED ACTIONS\n\n" + String.join("\n",notices) + "\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),message); err.print(message);
                }
            });
            return status[0];
        } catch (Exception e) { err.println("ERROR. " + e.getMessage()); return 2; }
    }

    private static double number(String text,String feature) throws IOException {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number at " + feature);
    }

    private static void key(Set<String> seen,String id) throws IOException {
        if (id.isBlank() || !seen.add(id)) throw new IOException("Empty or duplicate feature ID: " + id);
    }

    private static void published(Path path,Path results,List<String> notices) throws IOException {
        var seen = new HashSet<String>();
        var points = new ArrayList<ProteinVolcanoPlot.Point>();
        int discordant = 0;
        try (var in=textReader(path); var out=Files.newBufferedWriter(results.resolve("published.tsv"))) {
            if (!"feature\tfc\tlog2_fc\tp".equals(in.readLine())) throw new IOException("Expected feature, fc, log2_fc and p columns.");
            out.write("feature\tfc\tlog2_fc\tp\tneg_log10_p\tp_lt_0.05\tneg_log10_p_gt_1.3\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] v = line.split("\t",-1);
                if (v.length!=4) throw new IOException("Wrong published table width.");
                key(seen,v[0]); number(v[1],v[0]); double logFold=number(v[2],v[0]);
                double p = number(v[3],v[0]);
                if (p<0 || p>1) throw new IOException("p outside [0,1] for " + v[0]);
                points.add(new ProteinVolcanoPlot.Point(logFold,p));
                double log = -Math.log10(p);
                boolean raw = p<0.05, transformed = log>1.3;
                if (raw!=transformed) discordant++;
                out.write(line + "\t" + log + "\t" + raw + "\t" + transformed + "\n");
            }
        }
        if (seen.isEmpty()) throw new IOException("Empty results table.");
        ProteinVolcanoPlot.write(points,results.resolve("volcano.png"));
        if (discordant>0) notices.add(discordant+" rows differ between the two cutoffs. Select the intended definition before reporting significant proteins.");
    }

    private static void test(Path path,Path results,Map<String,String> opts,List<String> notices) throws IOException {
        var seen = new HashSet<String>();
        int unavailable = 0;
        try (var in=textReader(path); var out=Files.newBufferedWriter(results.resolve("tests.tsv"))) {
            String first=in.readLine(), second=in.readLine();
            if (first==null || second==null) throw new IOException("Missing matrix or group header.");
            String[] samples=first.split("\t",-1), groups=second.split("\t",-1);
            if (!samples[0].equals("feature") || !groups[0].equals("group") || samples.length!=groups.length)
                throw new IOException("Expected equal-width feature and group headers.");
            List<Integer> a=new ArrayList<>(), b=new ArrayList<>();
            var ids=new HashSet<String>();
            for (int i=1;i<samples.length;i++) {
                if (samples[i].isBlank() || !ids.add(samples[i])) throw new IOException("Missing or duplicate sample ID.");
                if (groups[i].equals(opts.get("case"))) a.add(i);
                else if (groups[i].equals(opts.get("control"))) b.add(i);
                else throw new IOException("Unknown group for sample "+samples[i]);
            }
            if (Math.min(a.size(),b.size())<2) throw new IOException("Each group needs at least two samples.");
            out.write("feature\tmean_difference\tstatistic\tdf\tp\tp_lt_0.05\n");
            for (String line; (line=in.readLine())!=null;) {
                var row=line.split("\t",-1);
                if (row.length!=groups.length) throw new IOException("Wrong row width for "+row[0]);
                key(seen,row[0]);
                double[] x=values(row,a), y=values(row,b);
                double diff=Arrays.stream(x).average().orElseThrow()-Arrays.stream(y).average().orElseThrow();
                try {
                    var stat=StatisticalTests.studentT(x,y,0,opts.get("variance").equals("pooled"),Alternative.TWO_SIDED,0.95);
                    out.write(row[0]+"\t"+diff+"\t"+stat.statistic()+"\t"+stat.parameters().get("df")+"\t"+stat.pValue()+"\t"+(stat.pValue()<0.05)+"\n");
                } catch (IllegalArgumentException e) {
                    out.write(row[0]+"\t"+diff+"\tNA\tNA\tNA\tNA\n"); unavailable++;
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("Empty abundance matrix.");
        if (unavailable>0) notices.add(unavailable+" rows have no estimable native t-test. Use the release-specific workflow to inspect its original fallback behavior.");
    }

    private static double[] values(String[] row,List<Integer> indexes) throws IOException {
        double[] values=new double[indexes.size()];
        for (int i=0;i<values.length;i++) values[i]=number(row[indexes.get(i)],row[0]);
        return values;
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }

    private static void workflow(Path input,Path work,Path dir,Map<String,String> opts,Map<Path,String> hashes,List<String> notices) throws Exception {
        String prep=required(opts,"preprocess");
        boolean raw=prep.equals("knn-log2-quantile");
        if (!raw && !Set.of("prepared","quantile").contains(prep)) throw new IOException("Unknown preprocessing method.");
        if (raw) {
            if (!Set.of("features","samples").contains(required(opts,"neighbors")) || !Set.of("missing","observed").contains(required(opts,"zero")))
                throw new IOException("Choose a KNN direction and zero-value policy.");
        } else if (opts.containsKey("neighbors") || opts.containsKey("zero")) throw new IOException("KNN options require raw preprocessing.");
        Path source=Path.of(required(opts,"source")).toAbsolutePath();
        if (!Files.isRegularFile(source)) throw new Missing("Restore the upstream R source listed in docs/metaboanalyst.md.");
        String h=hash(source);
        if (!SOURCE_HASHES.contains(h)) throw new IOException("Unexpected upstream source checksum. Restore a qualified revision.");
        hashes.put(source,h);
        Path script=work.resolve("driver.R");
        try (var stream=MetaboAnalystCli.class.getResourceAsStream("metaboanalyst.R")) {
            if (stream==null) throw new IOException("Missing packaged workflow.");
            Files.copy(stream,script);
        }
        Path pinned=work.resolve("upstream.R"); Files.copy(source,pinned);
        if (!hash(pinned).equals(h)) throw new IOException("Upstream source changed during setup.");
        var cmd=List.of(executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",script.toString(),input.toString(),
                pinned.toString(),prep,opts.get("case"),opts.get("control"),opts.get("variance"),opts.getOrDefault("neighbors",""),
                opts.getOrDefault("zero",""),work.resolve("results").toString());
        int timeout=integer(opts,"timeout-minutes",60,1,1440);
        Path log=dir.resolve("R.log");
        Process proc;
        try { proc=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException e) { throw new Missing("Could not start Rscript. Install R or set --rscript."); }
        try {
            if (!proc.waitFor(timeout,TimeUnit.MINUTES)) throw new IOException("Workflow timed out. Inspect R.log and retry with an appropriate timeout.");
        } finally {
            if (proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly); proc.destroyForcibly(); proc.waitFor(); }
        }
        if (proc.exitValue()==3) throw new Missing("An R dependency is unavailable. Inspect R.log for the package name, install it or skip this analysis.");
        if (proc.exitValue()!=0) throw new IOException("Upstream workflow failed. Inspect R.log before retrying.");
        Path warning=work.resolve("results/warnings.txt");
        if (Files.exists(warning)) notices.add(Files.readString(warning).strip());
    }
}
