/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import org.netlib.arpack.Dsaupd;
import org.netlib.arpack.Dseupd;
import org.netlib.util.doubleW;
import org.netlib.util.intW;

/** Sparse muon 0.1.2 ATAC normalization and truncated LSI. */
final class MuonCli {
    private MuonCli() {}

    private static final String HELP = """
            muon tfidf --counts TRIPLETS.tsv --out NEW
            muon lsi --counts TRIPLETS.tsv [--components 50] --out NEW
              Supply cell, peak, count columns grouped by cell, one entry per pair.
              Both commands apply the muon 0.1.2 default TF-IDF to raw counts.
              LSI also writes scaled cell embeddings, peak loadings and component SDs.
              Choose fewer components than cells and peaks, and no more than the rank.
              SKIP3. Restore missing input. FAIL2. Check counts, grouping and rank.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = switch (args[0]) {
                case "tfidf" -> Set.of("counts","out");
                case "lsi" -> Set.of("counts","components","out");
                default -> throw new IllegalArgumentException("Choose tfidf or lsi");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("muon",args[0],opts,out,err,(dir,m,w) -> {
                var counts = input(opts,"counts");
                m.put("counts_sha256",counts.sha256());
                var x = new SparseCounts();
                x.read(counts.path());
                x.normalize(w);
                m.put("cells",x.cells.size());
                m.put("peaks",x.peaks.size());
                m.put("nonzero",x.size);
                m.put("scale_factor",10000);
                if (args[0].equals("lsi")) {
                    int k = positive(opts.getOrDefault("components","50"),"components");
                    m.put("components",k);
                    lsi(x,k,dir);
                }
                x.write(dir);
                counts.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See muon --help.");
            return 2;
        }
    }

    private static final class SparseCounts {
        final List<String> cells = new ArrayList<>(), peaks = new ArrayList<>();
        int size;
        int[] row = new int[1024], col = new int[1024];
        double[] value = new double[1024];

        void read(Path path) throws IOException {
            var peakIds = new HashMap<String,Integer>();
            var seen = new HashSet<String>();
            var inRow = new BitSet();
            try (var input = open(path,"cell","peak","count")) {
                for (var record : input) {
                    String cell = field(record,"cell"), peak = field(record,"peak");
                    if (cells.isEmpty() || !cell.equals(cells.get(cells.size()-1))) {
                        if (!seen.add(cell)) throw new IOException("Group all records for cell " + cell);
                        cells.add(cell);
                        inRow.clear();
                    }
                    int j = peakIds.computeIfAbsent(peak,p -> { peaks.add(p); return peaks.size()-1; });
                    if (inRow.get(j)) throw new IOException("Duplicate cell and peak pair at row " + record.getRecordNumber());
                    inRow.set(j);
                    String text = field(record,"count");
                    double x;
                    if (text.equals("1")) x = 1;
                    else {
                        var exact = new java.math.BigDecimal(text);
                        if (exact.signum() < 0 || exact.compareTo(java.math.BigDecimal.valueOf(1L<<53)) > 0
                                || exact.stripTrailingZeros().scale() > 0)
                            throw new IOException("Supply nonnegative integer counts up to 2^53 at row " + record.getRecordNumber());
                        x = exact.doubleValue();
                    }
                    if (x == 0) continue;
                    if (size == value.length) {
                        int next = Math.addExact(size,size/2);
                        row = Arrays.copyOf(row,next);
                        col = Arrays.copyOf(col,next);
                        value = Arrays.copyOf(value,next);
                    }
                    row[size] = cells.size()-1;
                    col[size] = j;
                    value[size++] = x;
                }
            }
            if (size == 0) throw new IOException("Provide at least one positive count");
        }

        void normalize(List<String> warnings) {
            double[] depth = new double[cells.size()], total = new double[peaks.size()];
            for (int i=0; i<size; i++) {
                depth[row[i]] += value[i];
                total[col[i]] += value[i];
            }
            long emptyCells = Arrays.stream(depth).filter(v -> v == 0).count();
            long emptyPeaks = Arrays.stream(total).filter(v -> v == 0).count();
            if (emptyCells + emptyPeaks > 0)
                warnings.add("Kept " + emptyCells + " empty cells and " + emptyPeaks
                        + " empty peaks as zero rows and columns. Review filtering before interpretation.");
            for (int j=0; j<total.length; j++)
                if (total[j] > 0) total[j] = Math.log1p(cells.size()/total[j]);
            for (int i=0; i<size; i++)
                value[i] = Math.log1p(value[i]/depth[row[i]]*10000) * total[col[i]];
        }

        // Apply X or X' without forming a dense Gram matrix.
        void multiply(boolean transpose, double[] x, int from, double[] y, int to) {
            int[] in = transpose ? row : col, out = transpose ? col : row;
            Arrays.fill(y,to,to+(transpose ? peaks.size() : cells.size()),0);
            for (int i=0; i<size; i++) y[to+out[i]] += value[i]*x[from+in[i]];
        }

        void write(Path dir) throws IOException {
            try (var t = output(dir,"tfidf.tsv","cell","peak","tfidf")) {
                for (int i=0; i<size; i++) t.printRecord(cells.get(row[i]),peaks.get(col[i]),value[i]);
            }
            try (var t = output(dir,"cells.tsv","cell")) {
                for (String id : cells) t.printRecord(id);
            }
            try (var t = output(dir,"peaks.tsv","peak")) {
                for (String id : peaks) t.printRecord(id);
            }
        }
    }

    // f2j ARPACK retains state between reverse-communication calls.
    private static synchronized void lsi(SparseCounts x, int k, Path dir) throws IOException {
        int cells = x.cells.size(), peaks = x.peaks.size(), n = Math.min(cells,peaks);
        if (k >= n) throw new IOException("Reduce components below min(cells,peaks) = " + n);
        boolean left = cells <= peaks;
        int ncv = (int)Math.min(n,Math.max(20,2L*k+1));
        long basisLength = (long)n*ncv, auxLength = (long)ncv*(ncv+8L);
        Runtime vm = Runtime.getRuntime();
        long free = vm.maxMemory() - (vm.totalMemory()-vm.freeMemory());
        if (basisLength > Integer.MAX_VALUE-8 || auxLength > Integer.MAX_VALUE-8
                || 8L*(basisLength + auxLength + (long)n*k + 6L*n + Math.max(cells,peaks) + ncv) > free*0.85)
            throw new IOException("Insufficient LSI workspace. Reduce components or increase the Java heap with -Xmx.");
        intW ido = new intW(0), info = new intW(1);
        doubleW tol = new doubleW(0);
        int[] param = new int[11], ptr = new int[11];
        param[0] = 1; // exact shifts
        param[2] = Math.max(300,Math.multiplyExact(n,10));
        param[6] = 1; // standard eigenproblem
        double[] residual = new Random(42).doubles(n,-1,1).toArray();
        double[] basis = new double[Math.multiplyExact(n,ncv)];
        double[] work = new double[Math.multiplyExact(3,n)];
        double[] aux = new double[Math.multiplyExact(ncv,ncv+8)];
        double[] scratch = new double[Math.max(cells,peaks)];
        while (true) {
            Dsaupd.dsaupd(ido,"I",n,"LM",k,tol,residual,0,ncv,basis,0,n,
                    param,0,ptr,0,work,0,aux,0,aux.length,info);
            if (ido.val == 99) break;
            if (ido.val != 1 && ido.val != -1) throw new IOException("Unexpected ARPACK request " + ido.val);
            x.multiply(left,work,ptr[0]-1,scratch,0);
            x.multiply(!left,scratch,0,work,ptr[1]-1);
        }
        if (info.val != 0 || param[4] < k)
            throw new IOException("LSI did not converge (ARPACK " + info.val + "). Reduce components or check rank.");
        double[] eigen = new double[k], vectors = new double[Math.multiplyExact(n,k)];
        Dseupd.dseupd(true,"A",new boolean[ncv],0,eigen,0,vectors,0,n,0,"I",n,"LM",
                new intW(k),tol.val,residual,0,ncv,basis,0,n,param,0,ptr,0,work,0,aux,0,aux.length,info);
        if (info.val != 0) throw new IOException("ARPACK eigenvector failure " + info.val + ". Check rank.");

        try (var sd = output(dir,"components.tsv","component","singular_value","stdev");
             var emb = output(dir,"embeddings.tsv","cell","component","embedding");
             var load = output(dir,"loadings.tsv","peak","component","loading")) {
            double[] back = new double[n];
            for (int j=k-1; j>=0; j--) {
                int offset = n*j;
                if (!(eigen[j] > eigen[k-1]*1e-14))
                    throw new IOException("Numerically singular component. Reduce components.");
                double sigma = Math.sqrt(eigen[j]);
                x.multiply(left,vectors,offset,scratch,0);
                for (int i=0; i<scratch.length; i++) scratch[i] /= sigma;
                x.multiply(!left,scratch,0,back,0);
                double err = 0;
                for (int i=0; i<n; i++) {
                    double r = back[i]/sigma-vectors[offset+i];
                    err += r*r;
                }
                if (!(err < 1e-12)) throw new IOException("Unstable LSI result. Reduce components.");
                double[] u = left ? vectors : scratch, v = left ? scratch : vectors;
                int a = left ? offset : 0, b = left ? 0 : offset;
                double mean = Arrays.stream(u,a,a+cells).average().orElseThrow();
                double ss = 0;
                for (int i=0; i<cells; i++) ss += (u[a+i]-mean)*(u[a+i]-mean);
                if (!(ss > 1e-24)) throw new IOException("Cannot scale constant cell scores. Check cell diversity.");
                sd.printRecord(k-j,sigma,sigma/Math.sqrt(cells-1));
                double scale = Math.sqrt(ss/cells);
                for (int i=0; i<cells; i++) emb.printRecord(x.cells.get(i),k-j,(u[a+i]-mean)/scale);
                for (int i=0; i<peaks; i++) load.printRecord(x.peaks.get(i),k-j,v[b+i]);
            }
        }
    }
}
