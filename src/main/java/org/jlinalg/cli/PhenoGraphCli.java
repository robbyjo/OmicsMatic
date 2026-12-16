/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R008 clustering and comparison of Harmony-adjusted cell PCs. */
final class PhenoGraphCli {
    private PhenoGraphCli() {}

    private static final String HELP = """
            phenograph cluster --preset sweep|broad|cd4 --pcs PCS.tsv --python EXE --out NEW
                               [--seed N] [--graphs yes|no] [--timeout SECONDS]
              Use PhenoGraph 1.5.7 with Harmony-adjusted PCs (cell, PC1, PC2, ...).
              sweep uses Louvain at 19 settings, k=10..100 step 5. No seed available.
              broad uses Leiden at k=15, resolution 0.2. cd4 uses k=60, resolution 0.08
              on separately preprocessed CD4 cells. Optional --seed is for Leiden only.
              --graphs yes retains each sparse lower-triangle graph (large). Default no.
            phenograph compare --assignments TABLE.tsv --out NEW
              Native adjusted Rand matrix across two or more integer label columns.
              Include one unique cell ID per row under cell. Count -1 as a shared label.
            SKIP3. Restore missing files or the required environment in docs/phenograph.md.
            FAIL2. Correct the input or runtime error, then rerun with a fresh output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = switch (args[0]) {
                case "cluster" -> Set.of("pcs","preset","python","out","seed","timeout","graphs");
                case "compare" -> Set.of("assignments","out");
                default -> throw new IllegalArgumentException("Expected phenograph cluster or compare");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options);
            return VariantScoreAnalysis.execute("phenograph",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("compare")) compare(opts,dir,m);
                else cluster(opts,dir,m,w);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See phenograph --help.");
            return 2;
        }
    }

    private record Preset(String algorithm, int[] ks, Double resolution) {}

    private static Preset preset(String name) {
        return switch (name) {
            case "sweep" -> new Preset("louvain",IntStream.rangeClosed(2,20).map(i -> i*5).toArray(),null);
            case "broad" -> new Preset("leiden",new int[]{15},0.2);
            case "cd4" -> new Preset("leiden",new int[]{60},0.08);
            default -> throw new IllegalArgumentException("Select --preset sweep, broad or cd4");
        };
    }

    private static void cluster(Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String name = FollowupSupport.required(opts,"preset");
        Preset preset = preset(name);
        boolean sweep = name.equals("sweep");
        String keep = opts.getOrDefault("graphs","no");
        if (!Set.of("yes","no").contains(keep)) throw new IOException("Select --graphs yes or no");
        int timeout = positive(opts.getOrDefault("timeout","7200"),"timeout");
        String seed = "auto";
        if (opts.containsKey("seed")) {
            if (sweep) throw new IOException("The Louvain sweep has no seed option");
            try {
                int n = Integer.parseInt(opts.get("seed"));
                if (n < 0) throw new NumberFormatException();
                seed = Integer.toString(n);
            } catch (NumberFormatException badSeed) {
                throw new IOException("Use an integer Leiden seed from 0 to 2147483647");
            }
        }
        Pin pcs = input(opts,"pcs");
        List<String> cells = new ArrayList<>();
        Path matrix = dir.resolve("pcs.txt");
        try (var rows = open(pcs.path(),"cell"); var raw = Files.newBufferedWriter(matrix)) {
            var names = rows.getHeaderNames().stream().filter(s -> !s.equals("cell")).toList();
            if (names.isEmpty()) throw new IOException("Supply at least one PC column");
            for (int i=0;i<names.size();i++) if (!names.get(i).equals("PC"+(i+1)))
                throw new IOException("Use consecutive PC headers PC1, PC2, ... and no metadata columns");
            var seen = new HashSet<String>();
            for (var row : rows) {
                String id = field(row,"cell");
                if (!seen.add(id)) throw new IOException("Duplicate cell identifier at row "+row.getRecordNumber());
                cells.add(id);
                for (String col : names) {
                    raw.write(Double.toString(number(field(row,col),col)));
                    raw.write(' ');
                }
                raw.newLine();
            }
            m.put("dimensions",names.size());
        }
        int kMax = preset.ks()[preset.ks().length-1];
        if (cells.size() <= kMax) throw new IOException("Supply more than "+kMax+" cells for "+name);
        pcs.check();
        Pin python = input(opts,"python");
        Path log = dir.resolve("engine.log");
        int status = process(List.of(python.path().toString(),"-I","-B","-X","utf8","-c",
                PhenoGraphRuntime.CODE,name,seed,keep),log,dir,timeout);
        if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                "Restore the PhenoGraph 1.5.7 environment in docs/phenograph.md. " + diagnostic(log));
        if (status != 0) throw new IOException("PhenoGraph exited " + status +
                ". Inspect the PCs and runtime versions. " + diagnostic(log));
        python.check();
        Files.delete(matrix);
        if (!Files.isRegularFile(dir.resolve("runtime.tsv"))) throw new IOException("Missing PhenoGraph runtime record");
        int[][] labels = collect(dir,cells,preset,keep.equals("yes"),warnings);
        String[] names = Arrays.stream(preset.ks()).mapToObj(k -> "k"+k).toArray(String[]::new);
        try (var table = output(dir,"assignments.tsv",header("cell",names))) {
            Object[] record = new Object[names.length+1];
            for (int i=0;i<cells.size();i++) {
                record[0] = cells.get(i);
                for (int j=0;j<labels.length;j++) record[j+1] = labels[j][i];
                table.printRecord(record);
            }
        }
        if (sweep) {
            matrix(dir,names,labels);
            warnings.add("WARNING. Louvain uses random restarts without a seed. Compare repeat runs before selecting k.");
        } else if (seed.equals("auto")) {
            warnings.add("WARNING. Leiden used its default random initialization. Pass --seed to repeat under the same environment.");
        }
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warn")))
                warnings.add("WARNING. Review upstream warnings in engine.log.");
        }
        m.put("pcs_sha256",pcs.sha256());
        m.put("cells",cells.size());
        m.put("python_sha256",python.sha256());
        m.put("preset",name);
        m.put("algorithm",preset.algorithm());
        m.put("k",Arrays.stream(preset.ks()).boxed().toList());
        if (!sweep) {
            m.put("resolution",preset.resolution());
            m.put("seed",seed);
        }
        m.put("graphs",keep);
    }

    private static String[] header(String first,String[] names) {
        String[] headers = new String[names.length+1];
        headers[0] = first;
        System.arraycopy(names,0,headers,1,names.length);
        return headers;
    }

    private static int[][] collect(Path dir,List<String> cells,Preset preset,boolean keep,
                                   List<String> warnings) throws IOException {
        int[][] labels = new int[preset.ks().length][cells.size()];
        var raw = dir.resolve("scores.tsv");
        if (!Files.isRegularFile(raw)) throw new IOException("No clustering scores");
        try (var table = open(raw,"k","components","edges","q");
             var runs = output(dir,"runs.tsv","k","backend","resolution","components","edges","q","clusters","outliers")) {
            int j=0;
            for (var row : table) {
                int k = positive(field(row,"k"),"k");
                int components = positive(field(row,"components"),"components");
                int edges = positive(field(row,"edges"),"edges");
                double q = number(field(row,"q"),"modularity");
                if (j >= labels.length || k != preset.ks()[j] || components > cells.size()
                        || edges > (long)cells.size()*k) throw new IOException("Unexpected graph metadata for k="+k);
                Path graph = dir.resolve("graph-"+k+".npz");
                if (keep && (!Files.isRegularFile(graph) || Files.size(graph)==0))
                    throw new IOException("Missing sparse graph for k="+k);
                var calls = dir.resolve("calls-"+k+".txt");
                if (!Files.isRegularFile(calls)) throw new IOException("Missing assignments for k="+k);
                int outliers = 0;
                var distinct = new HashSet<Integer>();
                try (var reader = Files.newBufferedReader(calls)) {
                    for (int i=0;i<cells.size();i++) {
                        int v = label(reader.readLine());
                        if (v == -1) outliers++;
                        else distinct.add(v);
                        labels[j][i] = v;
                    }
                    if (reader.readLine()!=null) throw new IOException("Extra assignments at k="+k);
                }
                Files.delete(calls);
                if (outliers>0) warnings.add("WARNING. At k="+k+", "+outliers+
                        " cells are outliers (-1). Review them before annotation. Comparisons treat -1 as one label.");
                runs.printRecord(k,preset.algorithm(),preset.resolution()==null ? "." : preset.resolution(),
                        components,edges,q,distinct.size(),outliers);
                j++;
            }
            if (j != labels.length) throw new IOException("Incomplete PhenoGraph sweep");
        }
        Files.delete(raw);
        return labels;
    }

    private static int label(String text) throws IOException {
        try {
            int n = Integer.parseInt(text);
            if (n >= -1) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected one integer label of -1 or higher per cell and setting");
    }

    private static void compare(Map<String,String> opts,Path dir,Map<String,Object> m) throws IOException {
        Pin assignments = input(opts,"assignments");
        try (var table = open(assignments.path(),"cell")) {
            String[] names = table.getHeaderNames().stream().filter(s -> !s.equals("cell")).toArray(String[]::new);
            if (names.length < 2 || Arrays.asList(names).contains("setting"))
                throw new IOException("Provide at least two assignment columns and reserve the name setting");
            var ids = new HashSet<String>();
            int size = 0;
            int[][] labels = new int[names.length][1024];
            for (var row : table) {
                if (!ids.add(field(row,"cell"))) throw new IOException("Duplicate cell identifier");
                for (int j=0;j<names.length;j++) {
                    if (size==labels[j].length) labels[j] = Arrays.copyOf(labels[j],size*2);
                    labels[j][size] = label(field(row,names[j]));
                }
                size++;
            }
            if (size==0) throw new IOException("Supply at least one cell");
            for (int j=0;j<names.length;j++) labels[j] = Arrays.copyOf(labels[j],size);
            matrix(dir,names,labels);
            m.put("assignments_sha256",assignments.sha256());
            m.put("cells",size);
            m.put("settings",names.length);
        }
        assignments.check();
    }

    private static void matrix(Path dir,String[] names,int[][] labels) throws IOException {
        double[][] result = new double[names.length][names.length];
        for (int i=0;i<names.length;i++) {
            result[i][i] = 1;
            for (int j=0;j<i;j++) result[i][j] = result[j][i] = adjustedRand(labels[i],labels[j]);
        }
        try (var table = output(dir,"adjusted-rand.tsv",header("setting",names))) {
            Object[] record = new Object[names.length+1];
            for (int i=0;i<names.length;i++) {
                record[0] = names[i];
                for (int j=0;j<names.length;j++) record[j+1] = result[i][j];
                table.printRecord(record);
            }
        }
    }

    /** Count unordered pairs in incrementally populated contingency cells and margins. */
    static double adjustedRand(int[] a,int[] b) {
        if (a.length!=b.length || a.length==0) throw new IllegalArgumentException("Mismatched or empty label vectors");
        var rows = new HashMap<Integer,Integer>();
        var cols = new HashMap<Integer,Integer>();
        var both = new HashMap<Long,Integer>();
        long x=0, y=0, z=0;
        for (int i=0;i<a.length;i++) {
            long key = ((long)a[i] << 32) | (b[i] & 0xffffffffL);
            x += rows.merge(a[i],1,Integer::sum)-1;
            y += cols.merge(b[i],1,Integer::sum)-1;
            z += both.merge(key,1,Integer::sum)-1;
        }
        if (x==z && y==z) return 1.0;
        // Products of pair counts can exceed 64 bits for a typical tissue section.
        BigInteger pairs = BigInteger.valueOf((long)a.length*(a.length-1)/2);
        BigInteger twiceExpected = BigInteger.valueOf(x).multiply(BigInteger.valueOf(y)).shiftLeft(1);
        BigInteger numerator = pairs.multiply(BigInteger.valueOf(2*z)).subtract(twiceExpected);
        BigInteger denominator = pairs.multiply(BigInteger.valueOf(x+y)).subtract(twiceExpected);
        return numerator.doubleValue()/denominator.doubleValue();
    }
}
