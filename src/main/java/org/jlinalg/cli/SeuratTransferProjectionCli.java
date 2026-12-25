/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratTransfer.Matrix;
import org.jlinalg.singlecell.SeuratTransferProjection;
import org.jlinalg.singlecell.SeuratTransferProjection.Basis;
import org.jlinalg.singlecell.SeuratTransferProjection.Layer;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Prepare expression inputs for the same transfer engine used by coordinate replay. */
final class SeuratTransferProjectionCli {
    private SeuratTransferProjectionCli() {}
    record Coordinates(Matrix reference, Matrix query) {}

    static void validate(Map<String,String> opts, boolean discover) throws IOException {
        if (!opts.containsKey("projection")) {
            for (var key : List.of("features","dims","components","pca","reference-pcs","loadings","sct-model","depths"))
                if (opts.containsKey(key)) throw new IOException("--" + key + " requires --projection sct or log");
            return;
        }
        String layer = opts.get("projection");
        if (!discover || !Set.of("log","sct").contains(layer) || !opts.containsKey("features"))
            throw new IOException("Use --projection sct or log with --reference, --query and --features");
        String pca = opts.getOrDefault("pca","gram");
        if (!Set.of("exact","gram","saved").contains(pca))
            throw new IOException("Use --pca gram, exact or saved");
        if (pca.equals("saved") != opts.containsKey("reference-pcs")
                || pca.equals("saved") != opts.containsKey("loadings"))
            throw new IOException("Supply --reference-pcs and --loadings together with --pca saved");
        if (opts.containsKey("sct-model") != opts.containsKey("depths")
                || (opts.containsKey("sct-model") && !layer.equals("sct")))
            throw new IOException("Use --sct-model and --depths together with --projection sct and query UMI counts");
        if (opts.containsKey("dims") && opts.containsKey("components"))
            throw new IOException("Choose --dims or --components");
    }

    static Coordinates run(Map<String,String> opts, Path dir, Map<String,Pin> pins,
                           Map<String,Object> meta, List<String> warnings) throws IOException {
        var layer = Layer.valueOf(opts.get("projection").toUpperCase(Locale.ROOT));
        var basis = Basis.valueOf(opts.getOrDefault("pca","gram").toUpperCase(Locale.ROOT));
        boolean raw = pins.containsKey("sct-model");
        Matrix ref = read(opts, "reference", pins, layer == Layer.SCT);
        Matrix q = read(opts, "query", pins, layer == Layer.SCT && !raw);
        Pin panel = pins.get("features");
        int[] ri = SeuratIntegrate.selected(panel, ref.header());
        if (ri.length == 0) throw new IOException("Supply a nonempty ordered feature list");
        List<String> features = Arrays.stream(ri).mapToObj(j -> ref.header().get(j+1)).toList();
        double[][] x = subset(ref,ri);
        if (raw) {
            q = SeuratReferenceResiduals.transform(q,features,pins.get("sct-model"),pins.get("depths"));
            write(dir,"query-residuals.tsv","cell",q.ids(),features,q.data());
        }
        int[] qi = SeuratIntegrate.selected(panel, q.header());
        double[][] y = subset(q,qi);
        Matrix scores = null, loadings = null;
        if (basis == Basis.SAVED) {
            scores = SeuratTransfer.matrix(pins.get("reference-pcs"));
            loadings = SeuratTransfer.matrix(pins.get("loadings"),"feature");
            if (!ref.ids().equals(scores.ids()) || !features.equals(loadings.ids())
                    || !columns(scores).equals(columns(loadings)))
                throw new IOException("Match saved reference cells, ordered loadings, features and PC columns exactly");
            warnings.add("Saved reference coordinates and loadings must come from the same fitted PCA."
                    + " Check their provenance and selected feature set.");
        }
        int[] dims;
        if (opts.containsKey("components")) {
            dims = Arrays.stream(opts.get("components").split(",",-1)).mapToInt(Integer::parseInt).toArray();
        } else {
            int available = Math.min(Math.min(x.length,y.length)-1,ri.length);
            int d = FollowupSupport.integer(opts,"dims",30,1,available);
            if (d>available) throw new IOException("Supply --dims within the available cells and features");
            dims = IntStream.rangeClosed(1,d).toArray();
        }
        var result = SeuratTransferProjection.project(x,y,layer,basis,dims,
                scores==null ? null : scores.data(),loadings==null ? null : loadings.data());
        List<String> savedNames = scores == null ? null : columns(scores);
        var pc = Arrays.stream(dims).mapToObj(d -> savedNames == null ? "PC_" + d : savedNames.get(d-1)).toList();
        var kept = Arrays.stream(result.retained()).mapToObj(features::get).toList();
        var used = new HashSet<>(kept);
        try (var table = output(dir,"projection-features.tsv","feature","selected","reason")) {
            for (String name : features)
                table.printRecord(name, used.contains(name), used.contains(name) ? "used" : "constant_reference");
        }
        if (kept.size()!=features.size())
            warnings.add("Omitted "+(features.size()-kept.size())
                    +" constant reference features. Review projection-features.tsv.");
        write(dir,"loadings.tsv","feature",kept,pc,result.loadings());
        write(dir,"reference-pcs.tsv","cell",ref.ids(),pc,result.reference());
        write(dir,"query-pcs.tsv","cell",q.ids(),pc,result.query());
        meta.put("projection",opts.get("projection"));
        meta.put("reference_pca",basis.name().toLowerCase(Locale.ROOT));
        meta.put("components",Arrays.stream(dims).boxed().toList());
        meta.put("projection_features",kept.size());
        meta.put("recompute_residuals",raw);
        warnings.add(raw ? "Check the single fitted reference model, full library depths and SCT clipping."
                : layer == Layer.SCT ? "Verify signed SCT scale.data for both matrices. No model was refit."
                : "Supply log-normalized expression on a common scale. Query scaling uses reference statistics.");
        var header = new ArrayList<String>();
        header.add("cell");
        header.addAll(pc);
        return new Coordinates(new Matrix(ref.ids(),header,result.reference()),new Matrix(q.ids(),header,result.query()));
    }

    private static Matrix read(Map<String,String> opts, String key, Map<String,Pin> pins, boolean sparse)
            throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,key));
        if (Files.isDirectory(path)) {
            if (!sparse) throw new IOException("Only prepared SCT residuals accept matrix directories");
            return SeuratSctMatrix.read(path,key,pins);
        }
        Pin pin = AnalysisFileSupport.input(opts,key);
        for (Pin other : pins.values()) if (Files.isSameFile(pin.path(),other.path()))
            throw new IOException("Supply a separate matrix for --" + key);
        pins.put(key,pin);
        return SeuratTransfer.matrix(pin);
    }

    private static List<String> columns(Matrix m) {
        return m.header().subList(1,m.header().size());
    }

    private static double[][] subset(Matrix m, int[] idx) {
        double[][] a = new double[m.ids().size()][idx.length];
        for (int i=0; i<a.length; i++) for (int j=0; j<idx.length; j++) a[i][j] = m.data()[i][idx[j]];
        return a;
    }

    private static void write(Path dir, String file, String key, List<String> rows, List<String> columns,
                              double[][] data) throws IOException {
        var header = new ArrayList<String>();
        header.add(key);
        header.addAll(columns);
        try (var writer = output(dir,file,header.toArray(String[]::new))) {
            for (int i=0; i<data.length; i++) writer.printRecord(SeuratIntegrate.row(rows.get(i),data[i]));
        }
    }
}
