/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Reference search on aligned human ISS and nuclear RNA features, with optional raw-count transfer. */
final class AnnoyCli {
    private AnnoyCli() {}

    private static final String HELP = """
            annoy neighbors --reference GEX.tsv --query ISS.tsv --python EXE --out NEW
                            [--k N] [--jobs N] [--timeout SECONDS]
            annoy impute    --reference GEX.tsv --query ISS.tsv --counts ABSENT.tsv
                            --python EXE --out NEW [--k N] [--jobs N] [--timeout SECONDS]
              Use cell then identical ordered, preprocessed shared features for both matrices.
              R021 uses 15 approximate Euclidean neighbors and 10 trees in Python Annoy.
              --counts holds raw integer counts of reference-only genes by reference cell.
              impute also writes unrounded means for the selected neighbors.
              Defaults use Annoy's build parallelism and 3600 seconds. Set --jobs 1 to
              limit parallelism. See docs/literature/annoy.md for input preparation.
            SKIP3. Restore missing inputs or supply a Python environment with annoy==1.17.3.
            FAIL2. Fix the input or engine error and retry with a new output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = new HashSet<>(Set.of("reference","query","k","python","jobs","timeout","out"));
            if (args[0].equals("impute")) keys.add("counts");
            else if (!args[0].equals("neighbors")) throw new IllegalArgumentException("Expected neighbors or impute");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("annoy",args[0],options,out,err,
                    (dir,m,w) -> analyze(options,args[0].equals("impute"),dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See annoy --help.");
            return 2;
        }
    }

    private record Cell(String id, float[] vector) {}
    private record Matrix(List<String> features, List<Cell> cells) {}
    private record Counts(String[] header, int[][] values) {}

    private static void analyze(Map<String,String> opts, boolean impute, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        int k = positive(opts.getOrDefault("k","15"),"k");
        int jobs = opts.containsKey("jobs") ? FollowupSupport.integer(opts,"jobs",1,1,10) : -1;
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        Pin reference = input(opts,"reference"), query = input(opts,"query");
        Matrix ref = readMatrix(reference,dir.resolve("reference.bin"),null);
        if (k > ref.cells.size()) throw new IOException("Supply at least k reference cells or lower --k");
        Matrix iss = readMatrix(query,dir.resolve("query.bin"),ref.features);
        Pin counts = impute ? input(opts,"counts") : null;
        Counts genes = impute ? readCounts(counts,ref) : null;
        Pin python = input(opts,"python");
        int n = ref.cells.size(), q = iss.cells.size(), d = ref.features.size();
        Path log = dir.resolve("engine.log");
        int code = process(List.of(python.path().toString(),"-I","-B","-X","utf8","-c",AnnoyRuntime.CODE,
                ""+d,""+n,""+q,""+k,""+jobs),log,dir,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable(
                "Provide --python with annoy==1.17.3 per docs/literature/annoy.md. " + diagnostic(log));
        if (code != 0) throw new IOException("Annoy exited " + code + ". Inspect the Python runtime. " + diagnostic(log));
        verifyRuntime(dir.resolve("runtime.tsv"));
        collect(dir,ref,iss,k,genes);
        reference.check();
        query.check();
        python.check();
        if (impute) {
            counts.check();
            manifest.put("counts_sha256",counts.sha256());
            manifest.put("imputed_features",genes.header.length-1);
            manifest.put("transfer","unrounded arithmetic mean of raw counts");
        }
        for (String file : List.of("query.bin","reference.bin","hits.tsv")) Files.delete(dir.resolve(file));
        manifest.put("reference_sha256",reference.sha256());
        manifest.put("query_sha256",query.sha256());
        manifest.put("python_sha256",python.sha256());
        manifest.put("reference_cells",n);
        manifest.put("query_cells",q);
        manifest.put("dimensions",d);
        manifest.put("neighbors",k);
        manifest.put("trees",10);
        manifest.put("build_jobs",jobs);
        manifest.put("metric","euclidean");
        manifest.put("search_k","Annoy default");
        warnings.add("WARNING. Annoy returns approximate neighbors. Distances were checked for the returned pairs only. "
                + "Check shared feature preprocessing before interpreting results."
                + (impute ? " Treat imputed means as estimates." : ""));
        if (Files.size(log)>0) warnings.add("WARNING. Annoy wrote diagnostics. Review engine.log.");
    }

    private static void verifyRuntime(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Missing Annoy runtime evidence");
        var lines = Files.readAllLines(file);
        if (lines.size()!=2 || !lines.get(0).equals("python\tannoy\textension_sha256")
                || !lines.get(1).matches("3\\.\\d+\\.\\S+\t1\\.17\\.3\t[0-9a-f]{64}"))
            throw new IOException("Invalid Annoy runtime evidence");
    }

    private static void checkHeader(List<String> header) throws IOException {
        if (header.size()<2 || !header.get(0).equals("cell") || header.stream().anyMatch(String::isBlank))
            throw new IOException("Supply cell first, then at least one named numeric feature");
    }

    private static Matrix readMatrix(Pin file, Path binary, List<String> expected) throws IOException {
        var cells = new ArrayList<Cell>();
        var seen = new HashSet<String>();
        try (var rows = open(file.path(),"cell");
             var raw = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(binary)))) {
            var header = rows.getHeaderNames();
            checkHeader(header);
            var features = header.subList(1,header.size());
            if (expected!=null && !features.equals(expected))
                throw new IOException("Use identical shared feature names in identical order");
            for (var row : rows) {
                String id = field(row,"cell");
                if (!seen.add(id)) throw new IOException("Duplicate cell at row " + row.getRecordNumber());
                float[] vector = new float[features.size()];
                for (int i=0;i<vector.length;i++) {
                    String name = features.get(i);
                    double v = number(field(row,name),name);
                    // Standardized inputs. Leave room for squared distances in the float32 index.
                    if (Math.abs(v)>1e12 || (v!=0 && Math.abs(v)<1e-12))
                        throw new IOException("Rescale nonzero feature magnitudes into [1e-12, 1e12] in " + name);
                    vector[i] = (float)v;
                    raw.writeFloat(vector[i]);
                }
                cells.add(new Cell(id,vector));
            }
            if (cells.isEmpty()) throw new IOException("No cells in " + file.path());
            return new Matrix(features,cells);
        }
    }

    private static Counts readCounts(Pin file, Matrix ref) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i=0;i<ref.cells.size();i++) index.put(ref.cells.get(i).id,i);
        try (var rows = open(file.path(),"cell")) {
            var header = rows.getHeaderNames();
            checkHeader(header);
            var genes = header.subList(1,header.size());
            if (!Collections.disjoint(genes,ref.features))
                throw new IOException("Supply only reference-only genes in --counts");
            int[][] counts = new int[index.size()][];
            for (var row : rows) {
                Integer i = index.remove(field(row,"cell"));
                if (i==null) throw new IOException("Unknown or duplicate reference cell in --counts");
                counts[i] = new int[genes.size()];
                for (int j=0;j<genes.size();j++) {
                    String raw = field(row,genes.get(j));
                    try {
                        int count = Integer.parseInt(raw);
                        if (count<0) throw new NumberFormatException();
                        counts[i][j] = count;
                    } catch (NumberFormatException ex) {
                        throw new IOException("Supply nonnegative integer raw counts for " + genes.get(j));
                    }
                }
            }
            if (!index.isEmpty()) throw new IOException("Missing reference cells in --counts");
            return new Counts(header.toArray(String[]::new),counts);
        }
    }

    static void checkDistance(float[] a, float[] b, double reported) throws IOException {
        double squared = 0;
        for (int j=0;j<a.length;j++) {
            double delta = (double)a[j]-b[j];
            squared += delta*delta;
        }
        double expected = Math.sqrt(squared);
        double tolerance = Math.min(1e-3, Math.max(2e-6, a.length*6e-8));
        if (!Double.isFinite(reported) || reported<0 || Math.abs(expected-reported)>tolerance*expected)
            throw new IOException("Annoy distance disagrees with the Euclidean distance on float32 features");
    }

    private static void collect(Path dir, Matrix ref, Matrix iss, int k, Counts counts) throws IOException {
        Path hits = dir.resolve("hits.tsv");
        if (!Files.isRegularFile(hits)) throw new IOException("Missing Annoy neighbors");
        try (var raw = Files.newBufferedReader(hits);
             var neighbors = output(dir,"neighbors.tsv","query","rank","reference","distance");
             var means = counts==null ? null : output(dir,"imputed.tsv",counts.header)) {
            for (int i=0;i<iss.cells.size();i++) {
                Cell cell = iss.cells.get(i);
                var seen = new HashSet<Integer>();
                double previous = 0;
                long[] totals = counts==null ? null : new long[counts.header.length-1];
                for (int rank=1;rank<=k;rank++) {
                    String line = raw.readLine();
                    if (line==null) throw new IOException("Missing Annoy hits");
                    String[] fields = line.split("\t",-1);
                    if (fields.length!=3 || Integer.parseInt(fields[0])!=i)
                        throw new IOException("Unexpected Annoy query order");
                    int index = Integer.parseInt(fields[1]);
                    if (index<0 || index>=ref.cells.size() || !seen.add(index))
                        throw new IOException("Unknown or repeated Annoy neighbor");
                    Cell hit = ref.cells.get(index);
                    double d = number(fields[2],"distance");
                    if (d<previous) throw new IOException("Unsorted Annoy neighbors");
                    checkDistance(cell.vector,hit.vector,d);
                    previous = d;
                    neighbors.printRecord(cell.id,rank,hit.id,d);
                    if (totals!=null) {
                        for (int g=0;g<totals.length;g++) totals[g] += counts.values[index][g];
                    }
                }
                if (means!=null) {
                    Object[] row = new Object[counts.header.length];
                    row[0] = cell.id;
                    for (int j=0;j<totals.length;j++) row[j+1] = totals[j]/(double)k;
                    means.printRecord(row);
                }
            }
            if (raw.readLine()!=null) throw new IOException("Extra Annoy hits");
        }
    }
}
