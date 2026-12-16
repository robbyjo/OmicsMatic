/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R046 per-sample quality assessment on the eight atlas metrics. */
final class ScAutoQcCli {
    private ScAutoQcCli() {}

    private static final String HELP = """
            scautoqc classify --input METRICS.tsv --python EXE --out NEW [--timeout 3600]
              Run the PanGIAtlas sample-level model with Teichlab sctk v0.1.1.
              TSV: sample, cell, n_counts, n_genes, percent_mito, percent_ribo, percent_hb,
              percent_top50, percent_soup, percent_spliced. Supply unlogged counts.
            scautoqc review --cells cells.tsv --labels LABELS.tsv --limit 20|50|80 --out NEW
              Join failed cluster calls with supplied CellTypist labels (sample, cell, celltypist).
              SKIP3. Restore missing files or the pinned Python environment.
              FAIL2. Correct malformed metrics or review the runtime error before retrying.
              Read WARNINGS.md and docs/scautoqc.md before excluding any cells.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (args[0].equals("review")) {
                var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                        Set.of("cells","labels","limit","out"));
                return VariantScoreAnalysis.execute("scautoqc","review",opts,out,err,
                        (dir,m,w) -> review(opts,dir,m,w));
            }
            if (!args[0].equals("classify")) throw new IllegalArgumentException("Use scautoqc classify");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","python","out","timeout"));
            return VariantScoreAnalysis.execute("scautoqc","classify",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scautoqc --help.");
            return 2;
        }
    }


    private static void review(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        int limit = positive(FollowupSupport.required(opts,"limit"),"limit");
        if (!LIMITS.contains(limit)) throw new IOException("Select a cluster limit of 20, 50 or 80");
        Pin input = input(opts,"cells"), labels = input(opts,"labels");
        Map<Cell,String> types = new HashMap<>();
        try (var table = open(labels.path(),"sample","cell","celltypist")) {
            for (var row : table) {
                var key = new Cell(field(row,"sample"),field(row,"cell"));
                if (types.putIfAbsent(key,field(row,"celltypist"))!=null)
                    throw new IOException("Duplicate CellTypist assignment for a sample and cell");
            }
        }
        int failures = 0;
        Map<String,Integer> counts = new LinkedHashMap<>();
        String flag = "cluster_"+limit;
        try (var table = open(input.path(),"sample","cell","qc_cluster",flag);
             var cells = output(dir,"failed.tsv","sample","cell","qc_cluster","celltypist");
             var stats = output(dir,"labels.tsv","celltypist","failed_cells")) {
            for (var row : table) {
                Cell key = new Cell(field(row,"sample"),field(row,"cell"));
                String label = types.remove(key);
                if (label==null) throw new IOException("Check for duplicate cells or missing CellTypist assignments");
                String pass = field(row,flag);
                if (pass.equals("0")) {
                    cells.printRecord(key.sample(),key.id(),field(row,"qc_cluster"),label);
                    failures++;
                    counts.merge(label,1,Integer::sum);
                } else if (!pass.equals("1")) throw new IOException("Expected binary "+flag);
            }
            if (!types.isEmpty()) throw new IOException("Unexpected extra CellTypist assignments");
            for (var e : counts.entrySet()) stats.printRecord(e.getKey(),e.getValue());
        }
        if (failures==0) warnings.add("WARNING. No failed cells at this setting. Review the threshold.");
        input.check();
        labels.check();
        manifest.put("cells_sha256",input.sha256());
        manifest.put("labels_sha256",labels.sha256());
        manifest.put("failed_cells",failures);
        manifest.put("mitochondrial_limit",limit);
    }

    private static final List<String> METRICS = List.of("n_counts","n_genes","percent_mito","percent_ribo",
            "percent_hb","percent_top50","percent_soup","percent_spliced");
    private record Cell(String sample,String id) {}
    private record Group(String sample,String cluster) {}
    private record Call(String cluster,double x,double y,int[] flags) {}
    private static final List<Integer> LIMITS = List.of(20,50,80);
    private static final class Totals {
        int size;
        final int[] passed = new int[3];
        void add(int[] flags) {
            size++;
            for (int i=0;i<3;i++) passed[i] += flags[2*i];
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        Pin data = input(opts,"input");
        Path prepared = dir.resolve("metrics.tsv");
        List<Cell> cells = prepare(data.path(),prepared);
        data.check();
        Pin python = input(opts,"python");
        Path log = dir.resolve("sctk.log");
        int status = process(List.of(python.path().toString(),"-I","-B","-X","utf8","-c",
                ScAutoQcRuntime.CODE,ScAutoQcRuntime.PIPELINE),log,dir,timeout);
        if (status==3) throw new VariantScoreAnalysis.Unavailable(
                "Provide Python with the sctk v0.1.1 environment in docs/scautoqc.md. " + diagnostic(log));
        if (status!=0) throw new IOException("SCTK exited " + status +
                ". Check the pinned environment and per-sample metric distributions. " + diagnostic(log));
        python.check();
        Path raw = dir.resolve("calls.tsv");
        if (!Files.isRegularFile(raw) || !Files.isRegularFile(dir.resolve("runtime.tsv")))
            throw new IOException("Incomplete SCTK output");
        audit(raw,cells,dir,warnings);
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(x -> x.toLowerCase(Locale.ROOT).contains("warn")))
                warnings.add("WARNING. Review upstream diagnostics in sctk.log for metric bounds and other warnings.");
        }
        Files.delete(prepared);
        Files.delete(raw);
        manifest.put("metric_file_sha256",data.sha256());
        manifest.put("python_sha256",python.sha256());
        manifest.put("sctk_pipeline_sha256",ScAutoQcRuntime.PIPELINE);
        manifest.put("cells",cells.size());
        manifest.put("samples",cells.stream().map(Cell::sample).distinct().count());
        manifest.put("mitochondrial_limits",LIMITS);
        manifest.put("resolution",.2);
        manifest.put("minimum_passing_fraction",.5);
    }

    private static List<Cell> prepare(Path input,Path target) throws IOException {
        List<Cell> cells = new ArrayList<>();
        Set<Cell> seen = new HashSet<>();
        var batch = new LinkedHashMap<String,Integer>();
        var sizes = new HashMap<String,Integer>();
        var names = new ArrayList<>(METRICS);
        names.add(0,"batch");
        try (var rows = open(input,"sample","cell");
             var compact = output(target.getParent(),target.getFileName().toString(),names.toArray(String[]::new))) {
            if (!rows.getHeaderNames().containsAll(METRICS)) throw new IOException("Supply all eight fields " + METRICS);
            for (var row : rows) {
                var cell = new Cell(field(row,"sample"),field(row,"cell"));
                if (!seen.add(cell)) throw new IOException("Duplicate sample and cell at record " + row.getRecordNumber());
                cells.add(cell);
                sizes.merge(cell.sample(),1,Integer::sum);
                Object[] record = new Object[9];
                record[0] = batch.computeIfAbsent(cell.sample(),k -> batch.size()+1);
                int i=1;
                for (String name : METRICS) {
                    double v = number(field(row,name),name);
                    if (v<0 || (name.startsWith("percent_") && v>100) || (name.startsWith("n_") && v==0))
                        throw new IOException("Use positive counts and percentages in [0,100]. Check " + name);
                    record[i++] = v;
                }
                compact.printRecord(record);
            }
        }
        if (sizes.isEmpty() || sizes.values().stream().anyMatch(n -> n<10))
            throw new IOException("Provide at least ten cells per sample for the ten-component fit");
        return cells;
    }

    static int tier(int[] flags,int offset) {
        for (int i=0;i<3;i++) if (flags[i*2+offset]==1) return LIMITS.get(i);
        return 100;
    }

    static boolean pass(int count,int size) { return 2L*count>=size; }

    private static void audit(Path raw,List<Cell> cells,Path dir,List<String> warnings) throws IOException {
        var groups = new LinkedHashMap<Group,Totals>();
        Call[] calls = new Call[cells.size()];
        try (var table = open(raw,"row","cluster","umap1","umap2","cell_20","cluster_20",
                "cell_50","cluster_50","cell_80","cluster_80")) {
            for (var row : table) {
                int index = Integer.parseInt(field(row,"row"));
                if (index<0 || index>=cells.size() || calls[index]!=null) throw new IOException("Unexpected SCTK row index");
                String cluster = field(row,"cluster");
                int[] flags = new int[6];
                int i=0;
                for (int limit : LIMITS) for (String name : List.of("cell_","cluster_")) {
                    String v = field(row,name+limit);
                    if (!v.equals("0") && !v.equals("1")) throw new IOException("Non-binary QC indicator");
                    flags[i++] = Integer.parseInt(v);
                }
                calls[index] = new Call(cluster,number(field(row,"umap1"),"UMAP 1"),number(field(row,"umap2"),"UMAP 2"),flags);
                var key = new Group(cells.get(index).sample(),cluster);
                groups.computeIfAbsent(key,k -> new Totals()).add(flags);
            }
        }
        int failedAll = 0;
        try (var rows = output(dir,"cells.tsv","sample","cell","qc_cluster","umap1","umap2",
                    "cell_20","cluster_20","cell_50","cluster_50","cell_80","cluster_80",
                    "pass_auto_filter","good_qc_cluster");
             var summary = output(dir,"clusters.tsv","sample","qc_cluster","cells","limit","passed","fraction","cluster_pass")) {
            for (int i=0;i<calls.length;i++) {
                Call call = calls[i];
                if (call==null) throw new IOException("SCTK omitted a cell");
                Cell cell = cells.get(i);
                int[] f = call.flags();
                Totals group = groups.get(new Group(cell.sample(),call.cluster()));
                for (int k=0;k<3;k++) if (pass(group.passed[k],group.size)!=(f[2*k+1]==1))
                    throw new IOException("SCTK cluster vote disagrees with the 50% rule. Check runtime versions");
                if (tier(f,1)==100) failedAll++;
                rows.printRecord(cell.sample(),cell.id(),call.cluster(),call.x(),call.y(),
                        f[0],f[1],f[2],f[3],f[4],f[5],tier(f,0),tier(f,1));
            }
            for (var e : groups.entrySet()) {
                Totals t = e.getValue();
                for (int k=0;k<3;k++) summary.printRecord(e.getKey().sample(),e.getKey().cluster(),
                        t.size,LIMITS.get(k),t.passed[k],(double)t.passed[k]/t.size,pass(t.passed[k],t.size)?1:0);
            }
        }
        if (failedAll>0) warnings.add("WARNING. " + failedAll + " cells failed cluster QC at every setting. "
                + "Review retained cells.tsv against cell-type labels before excluding them.");
    }
}
