/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import java.io.IOException;
import java.io.PrintStream;
import java.lang.reflect.Array;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.singlecell.SysviEncoder;

final class SysviEncode {
    private SysviEncode() {}

    private static final String HELP = """
            sysvi encode --model encoder.h5 --input normalized.h5ad --out NEW_DIR
            Compute posterior means in Java using the trained SysVI encoder exported by fit.
            Supply every trained feature by name, the registered expression layer
            in its training scale, and all registered batch and covariate columns. latent.tsv
            contains one indexed row per input cell. Read WARNINGS.md for errors and recovery.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        int offset = args.length > 0 && args[0].equals("encode") ? 1 : 0;
        if (args.length == offset || Arrays.stream(args).anyMatch(x -> x.equals("--help") || x.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, offset, args.length), Set.of("model", "input", "out"));
            return VariantScoreAnalysis.execute("sysvi", "encode", opts, out, err, (dir, report, warnings) -> {
                Path input = file(opts, "input"), model = file(opts, "model");
                var encoder = SysviEncoder.load(model);
                report.put("engine", "native-java");
                report.put("encoder_sha256", FollowupSupport.hash(model));
                report.put("input_sha256", FollowupSupport.hash(input));
                report.put("matrix", encoder.matrix());
                report.put("genes", encoder.features().size());
                report.put("latent_dimensions", encoder.dimensions());
                report.put("covariates", encoder.covariateNames());
                report.put("cells", evaluate(input, encoder, dir));
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sysvi encode --help.");
            return 2;
        }
    }

    private static Path file(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Supply --" + key + " at " + p);
        return p;
    }

    private static int evaluate(Path input, SysviEncoder encoder, Path out) throws IOException {
        try (var h = new HdfFile(input)) {
            if (!(h.getChild("obs") instanceof Group obs) || !(h.getChild("var") instanceof Group var))
                throw new IOException("Supply an AnnData input with obs and var dataframes.");
            Object[] cells = GsMapObs.index(obs), features = GsMapObs.index(var);
            var seen = new HashSet<String>();
            for (Object id : cells) if (id == null || id.toString().isEmpty() || !seen.add(id.toString()))
                throw new IOException("Supply distinct, nonempty cell identifiers.");
            if (cells.length == 0) throw new IOException("Supply at least one cell to embed.");
            var featureIndex = new HashMap<String,Integer>();
            for (int i = 0; i < features.length; i++) {
                if (features[i] == null || features[i].toString().isEmpty()
                        || featureIndex.putIfAbsent(features[i].toString(), i) != null)
                    throw new IOException("Supply distinct, nonempty gene identifiers.");
            }
            int[] selected = new int[encoder.features().size()];
            for (int i = 0; i < selected.length; i++) {
                String gene = encoder.features().get(i);
                Integer index = featureIndex.get(gene);
                if (index == null) throw new IOException("Query is missing a trained gene: " + gene);
                selected[i] = index;
            }
            var names = encoder.covariateNames();
            Object[][] columns = new Object[names.size()][];
            for (int i=0; i<columns.length; i++) {
                columns[i] = GsMapObs.column(obs, names.get(i));
                if (columns[i].length != cells.length) throw new IOException("Wrong obs column length for " + names.get(i));
            }
            String[] header = new String[encoder.dimensions()+1];
            header[0] = "cell";
            for (int j=1; j<header.length; j++) header[j] = "latent_" + j;
            try (var writer = VariantScoreAnalysis.output(out, "latent.tsv", header)) {
                rows(h.getByPath("/"+encoder.matrix()), cells.length, features.length, (row,x) -> {
                    Object[] values = new Object[columns.length];
                    for (int i=0; i<values.length; i++) values[i]=columns[i][row];
                    double[] trained = new double[selected.length];
                    for (int j = 0; j < selected.length; j++) trained[j] = x[selected[j]];
                    double[] latent = encoder.encode(trained,values);
                    Object[] record = new Object[latent.length+1];
                    record[0] = cells[row];
                    for (int i=0; i<latent.length; i++) record[i+1] = latent[i];
                    writer.printRecord(record);
                });
            }
            return cells.length;
        }
    }

    private interface RowSink { void write(int index, double[] x) throws IOException; }

    private static void rows(Node matrix, int cells, int genes, RowSink sink) throws IOException {
        if (matrix instanceof Dataset dense) {
            if (!Arrays.equals(dense.getDimensions(),new int[]{cells,genes})) throw new IOException("Dense H5AD matrix shape disagrees with obs or var.");
            int block = Math.max(1,262144/genes);
            for (int start=0; start<cells;) {
                int n = Math.min(block,cells-start);
                Object slab = dense.getDataFlat(new long[]{start,0},new int[]{n,genes});
                for (int i=0; i<n; i++) {
                    double[] row = new double[genes];
                    for (int j=0; j<genes; j++) row[j]=Array.getDouble(slab,i*genes+j);
                    sink.write(start+i,row);
                }
                start += n;
            }
            return;
        }
        if (!(matrix instanceof Group sparse) || sparse.getAttribute("encoding-type")==null || sparse.getAttribute("shape")==null)
            throw new IOException("Expected a dense, CSR or CSC matrix in the registered AnnData layer.");
        long[] shape = SawCellSummary.indices(sparse.getAttribute("shape").getData());
        if (!Arrays.equals(shape,new long[]{cells,genes})) throw new IOException("Sparse H5AD shape disagrees with obs or var.");
        Object enc = sparse.getAttribute("encoding-type").getData();
        String layout = (enc.getClass().isArray() ? Array.get(enc,0) : enc).toString();
        boolean csr = layout.equals("csr_matrix");
        if (!csr && !layout.equals("csc_matrix")) throw new IOException("Unsupported H5AD sparse encoding " + layout);
        Dataset dp = (Dataset)sparse.getChild("indptr"), di = (Dataset)sparse.getChild("indices"), dv = (Dataset)sparse.getChild("data");
        if (dp == null || di == null || dv == null) throw new IOException("Sparse AnnData input requires indptr, indices and data.");
        long[] ptr = SawCellSummary.indices(dp.getDataFlat());
        long size = SawNativeGef.vectorSize(dv);
        if (SawNativeGef.vectorSize(di)!=size || ptr.length!=(csr ? cells : genes)+1 || ptr[0]!=0 || ptr[ptr.length-1]!=size)
            throw new IOException("Sparse expression pointer or index lengths disagree.");
        for (int i=1; i<ptr.length; i++) if (ptr[i]<ptr[i-1]) throw new IOException("Sparse expression pointers must be nondecreasing.");
        if (csr) {
            for (int r=0; r<cells;) {
                int end=r+1;
                while (end<cells && end-r<512 && ptr[end+1]-ptr[r]<=262144) end++;
                int n=Math.toIntExact(ptr[end]-ptr[r]);
                Object indices = slice(di,ptr[r],n), data = slice(dv,ptr[r],n);
                for (int i=r; i<end; i++) {
                    double[] row=new double[genes];
                    for (long p=ptr[i]; p<ptr[i+1]; p++) {
                        int local=(int)(p-ptr[r]);
                        row[index(indices,local,genes)]+=Array.getDouble(data,local);
                    }
                    sink.write(i,row);
                }
                r=end;
            }
        } else {
            // Transpose CSC into row storage once; observed zeros stay implicit.
            Object idx=di.getDataFlat(), data=dv.getDataFlat();
            int[] offsets=new int[cells+1];
            for (int p=0; p<Math.toIntExact(size); p++) offsets[index(idx,p,cells)+1]++;
            for (int i=1; i<offsets.length; i++) offsets[i]=Math.addExact(offsets[i],offsets[i-1]);
            int[] next=offsets.clone(), columns=new int[Math.toIntExact(size)];
            double[] values=new double[columns.length];
            for (int j=0; j<genes; j++) for (int p=(int)ptr[j]; p<(int)ptr[j+1]; p++) {
                int pos=next[index(idx,p,cells)]++;
                columns[pos]=j;
                values[pos]=Array.getDouble(data,p);
            }
            for (int i=0; i<cells; i++) {
                double[] row=new double[genes];
                for (int p=offsets[i]; p<offsets[i+1]; p++) row[columns[p]]+=values[p];
                sink.write(i,row);
            }
        }
    }

    private static Object slice(Dataset d, long start, int n) {
        return n == 0 ? null : d.getDataFlat(new long[]{start},new int[]{n});
    }

    private static int index(Object data, int offset, int size) throws IOException {
        long n = SawCellSummary.integer(Array.get(data,offset));
        if (n<0 || n>=size) throw new IOException("Sparse expression index outside its axis.");
        return (int)n;
    }
}
