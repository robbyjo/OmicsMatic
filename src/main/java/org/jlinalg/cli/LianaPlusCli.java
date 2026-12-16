/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Human PanGIAtlas directed pair analysis and pooled LR programs. */
final class LianaPlusCli {
    private LianaPlusCli() {}

    private static final String HELP = """
            liana-plus infer --h5ad COUNTS.h5ad --python EXE --out NEW [--timeout 7200]
              Study R046. Use curated human small-intestine cells, layers['raw'] counts and
              donorID_unified, disease_simple and level_3_annot. Subsample within strata,
              normalize, pool and run LIANA 1.0.4 consensus for the study's directed pairs.
            liana-plus matrix --interactions interactions.tsv --out NEW
              Java pivot of lr_means by source, target, ligand_complex and receptor_complex.
            liana-plus programs --interactions interactions.tsv --python EXE --out NEW [--timeout 7200]
              Run that pivot then LIANA 1.0.4 NMF over ranks 1 through 40. Requires kneed.
              Review engine.log, WARNINGS.md and errors.tsv before interpreting factors.
              SKIP3. Restore missing inputs and providers. FAIL2. Correct errors and use a fresh directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String mode = args[0];
            var keys = switch (mode) {
                case "infer" -> Set.of("h5ad","python","out","timeout");
                case "matrix" -> Set.of("interactions","out");
                case "programs" -> Set.of("interactions","python","out","timeout");
                default -> throw new IllegalArgumentException("Use infer, matrix or programs");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("liana-plus", mode, opts, out, err, (dir,m,w) -> {
                boolean infer = mode.equals("infer");
                String key = infer ? "h5ad" : "interactions";
                Pin src = input(opts,key);
                m.put(key + "_sha256",src.sha256());
                if (infer) {
                    engine(opts,dir,m,w,mode,src.path().toString());
                    m.put("permutations",1000);
                    m.put("expression_proportion",0.05);
                    m.put("cell_cap_per_stratum",50);
                    m.put("seed",1337);
                    m.put("sampled_cells",cells(dir));
                    w.add("WARNING. LIANA pools all sampled cells. Compare the requested and observed pairs. "
                            + "Review engine.log for excluded cell types and missing resource members.");
                }
                var matrix = pivot(infer ? dir.resolve("interactions.tsv") : src.path(), dir, infer);
                m.put("observations",matrix.observations());
                m.put("cell_pairs",matrix.rows().size());
                m.put("molecular_pairs",matrix.columns().size());
                m.put("matrix_sha256",FollowupSupport.hash(dir.resolve("matrix.tsv")));
                if (mode.equals("programs")) {
                    engine(opts,dir,m,w,mode,"matrix.tsv");
                    int rank = factors(dir,matrix);
                    m.put("rank",rank);
                    m.put("max_iterations",1000);
                    m.put("seed",1337);
                    if (Math.min(matrix.rows().size(),matrix.columns().size()) < 40)
                        w.add("WARNING. Some candidate ranks exceed a matrix dimension. Inspect errors.tsv and factor stability.");
                }
                src.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See liana-plus --help.");
            return 2;
        }
    }

    private static void engine(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings,
                               String mode, String argument) throws Exception {
        Pin python = input(opts,"python");
        Path script = Files.writeString(dir.resolve("liana_engine.py"),LianaPlusRuntime.SCRIPT);
        Path log = dir.resolve("engine.log");
        int code = process(List.of(python.path().toString(),"-B","-X","utf8",script.toAbsolutePath().toString(),mode,argument),
                log,dir,positive(opts.getOrDefault("timeout","7200"),"timeout"));
        python.check();
        if (code == 3) throw new VariantScoreAnalysis.Unavailable(
                "Install liana==1.0.4 and the compatible dependencies in docs/liana-plus.md. " + diagnostic(log));
        if (code != 0) throw new IOException("LIANA+ " + mode + " failed. " + diagnostic(log));
        List<String> products = mode.equals("infer")
                ? List.of("versions.tsv","cells.tsv","requested_pairs.tsv","interactions.tsv")
                : List.of("versions.tsv","factor_scores.tsv","factor_loadings.tsv","rank.txt","errors.tsv");
        for (String name : products)
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name)) == 0)
                throw new IOException("LIANA+ did not produce " + name);
        try (var t = open(dir.resolve("versions.tsv"),"package","version")) {
            if (t.stream().noneMatch(r -> r.get("package").equals("liana") && r.get("version").equals("1.0.4")))
                throw new IOException("Missing LIANA 1.0.4 version record");
        }
        try (var lines = Files.lines(log)) {
            var flags = lines.filter(s -> s.toLowerCase(Locale.ROOT).contains("warning")).toList();
            if (flags.stream().anyMatch(s -> s.contains("ConvergenceWarning")))
                warnings.add("WARNING. At least one NMF fit reached 1000 iterations. Inspect engine.log and the rank curve before interpreting factors.");
            else if (!flags.isEmpty()) warnings.add("WARNING. LIANA+ reported warnings. Inspect engine.log before using these outputs.");
        }
        m.put("liana","1.0.4");
        m.put("python_sha256",python.sha256());
        m.put("engine_sha256",FollowupSupport.hash(script));
    }

    private static int cells(Path dir) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var t = open(dir.resolve("cells.tsv"),"cell","group")) {
            for (var r : t) {
                if (!ids.add(field(r,"cell"))) throw new IOException("Duplicate sampled barcode");
                field(r,"group");
            }
        }
        if (ids.isEmpty()) throw new IOException("No sampled barcodes");
        return ids.size();
    }

    record Matrix(List<String> rows, List<String> columns, long observations) {}
    private static String pair(String a,String b) throws IOException {
        for (String item : List.of(a,b))
            if (!item.equals(item.strip()) || item.indexOf('&') >= 0 || item.chars().anyMatch(Character::isISOControl))
                throw new IOException("Pair members cannot contain surrounding spaces, controls or ampersands");
        return a + "&" + b;
    }

    // Pandas pivot sorts Unicode code points. UTF-16 order differs for supplementary characters.
    private static int compare(String a, String b) {
        int k=0;
        while (k < Math.min(a.length(),b.length())) {
            int x = a.codePointAt(k), y = b.codePointAt(k);
            if (x != y) return Integer.compare(x,y);
            k += Character.charCount(x);
        }
        return Integer.compare(a.length(),b.length());
    }

    static Matrix pivot(Path input, Path dir, boolean checkInfer) throws IOException {
        Map<String,Map<String,Double>> data = new TreeMap<>(LianaPlusCli::compare);
        var names = new TreeSet<String>(LianaPlusCli::compare);
        long count = 0;
        try (var t = open(input,"source","target","ligand_complex","receptor_complex","lr_means")) {
            for (var r : t) {
                String src = field(r,"source"), dst = field(r,"target");
                String ct = pair(src,dst);
                String lr = pair(field(r,"ligand_complex"),field(r,"receptor_complex"));
                double mean = number(field(r,"lr_means"),"lr_means");
                if (mean < 0) throw new IOException("Negative lr_means for " + ct + " and " + lr);
                if (checkInfer) {
                    if (!src.equals("Mucous_gland_neck") && !dst.equals("Mucous_gland_neck") && !dst.equals("Epithelial_stem"))
                        throw new IOException("Unexpected directed pair " + ct);
                    for (String col : List.of("specificity_rank","magnitude_rank")) {
                        if (!t.getHeaderNames().contains(col)) throw new IOException("Missing " + col);
                        double rank = number(field(r,col),col);
                        if (rank < 0 || rank > 1) throw new IOException("Invalid " + col);
                    }
                }
                if (data.computeIfAbsent(ct,k -> new HashMap<>()).putIfAbsent(lr,mean) != null)
                    throw new IOException("Duplicate cell and interaction key " + ct + " and " + lr);
                names.add(lr);
                count++;
            }
        }
        if (count == 0) throw new IOException("No interactions to pivot");
        var header = new ArrayList<String>();
        header.add("ct");
        header.addAll(names);
        try (var t = VariantScoreAnalysis.output(dir,"matrix.tsv",header.toArray(String[]::new))) {
            Object[] values = new Object[header.size()];
            for (var entry : data.entrySet()) {
                values[0] = entry.getKey();
                for (int i=1; i<values.length; i++) values[i] = entry.getValue().getOrDefault(header.get(i),0d);
                t.printRecord(values);
            }
        }
        return new Matrix(List.copyOf(data.keySet()),List.copyOf(names),count);
    }

    static int factors(Path dir, Matrix matrix) throws IOException {
        int rank = positive(Files.readString(dir.resolve("rank.txt")).strip(),"rank");
        if (rank > 40) throw new IOException("Selected rank exceeds 40");
        try (var t = open(dir.resolve("errors.tsv"),"k","error")) {
            int i = 0;
            for (var r : t)
                if (positive(field(r,"k"),"k") != ++i || number(field(r,"error"),"error") < 0)
                    throw new IOException("Expected ordered ranks with nonnegative errors");
            if (i != 40) throw new IOException("Expected errors for all ranks from 1 to 40");
        }
        loadings(dir.resolve("factor_scores.tsv"),"ct",matrix.rows(),rank);
        loadings(dir.resolve("factor_loadings.tsv"),"lr",matrix.columns(),rank);
        return rank;
    }

    private static void loadings(Path file, String label, List<String> index, int rank) throws IOException {
        List<String> header = new ArrayList<>();
        header.add(label);
        for (int i=1;i<=rank;i++) header.add("Factor" + i);
        try (var t = open(file,label)) {
            if (!header.equals(t.getHeaderNames())) throw new IOException("Invalid factor columns in " + file);
            int i=0;
            for (var r : t) {
                if (i >= index.size() || !field(r,label).equals(index.get(i++)))
                    throw new IOException("Misaligned factor rows in " + file);
                for (String col : header.subList(1,header.size()))
                    if (number(field(r,col),col) < 0) throw new IOException("Negative loading in " + file);
            }
            if (i != index.size()) throw new IOException("Incomplete factor rows in " + file);
        }
    }
}
