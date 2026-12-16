/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class ScaterCli {
    private static final String HELP="""
            scater pca --input ASSAY.mtx[.gz] --genes GENES.txt --cells CELLS.txt --out NEW
              [--features HVG.txt | --ntop 500] [--components 50] [--scale false|true]
              [--solver auto|sparse|dense]
              Supply normalized log-expression, with genes in rows and cells in columns.
              Each identifier file contains one ID per line and no header. An explicit
              feature list retains its order. Results: embedding.tsv, loadings.tsv, variance.tsv.
            scater pca-original|umap-original --sce INPUT.rds --out NEW [options]
              See operation --help for the original Bioconductor runtime and input options.
            """;

    private ScaterCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length>0 && Set.of("pca-original","umap-original").contains(args[0]))
            return ScaterOriginal.run(args,out,err);
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        if (!args[0].equals("pca")) {
            err.println("FAIL2. Unknown scater operation. See scater --help."); return 2;
        }
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","genes","cells","features","ntop","scale","components","solver","out"));
            return VariantScoreAnalysis.execute("scater","pca",options,out,err,
                    (work,manifest,warnings)->analyze(work,options,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See scater pca --help."); return 2;
        }
    }

    private static void analyze(Path work,Map<String,String> o,Map<String,Object> m,List<String> warnings) throws IOException {
        Path matrix=Path.of(FollowupSupport.required(o,"input"));
        Path genesFile=Path.of(FollowupSupport.required(o,"genes"));
        Path cellsFile=Path.of(FollowupSupport.required(o,"cells"));
        var genes=ScaterAssay.names(genesFile,true);
        var cells=ScaterAssay.names(cellsFile,true);
        m.put("genes_sha256",FollowupSupport.hash(genesFile));
        String solver=o.getOrDefault("solver","auto");
        if (!Set.of("auto","sparse","dense").contains(solver)) throw new IOException("Expected --solver auto, sparse or dense");
        int ntop=FollowupSupport.integer(o,"ntop",500,1,Integer.MAX_VALUE);
        int components=FollowupSupport.integer(o,"components",50,1,Integer.MAX_VALUE);
        boolean scale=FollowupSupport.bool(o,"scale",false);
        var subset=o.containsKey("features") ? ScaterAssay.names(Path.of(o.get("features")),false) : null;
        if (o.containsKey("ntop") && subset!=null)
            warnings.add("--features overrides --ntop, as in scater. The supplied feature order was used.");
        ScaterAssay a=ScaterAssay.read(matrix,genes,cells,subset,ntop,scale);
        int available=Math.min(a.features.size(),cells.size());
        int k=Math.min(components,available);
        if (components>available) warnings.add("Requested "+components+" components. Only "+available+
                " components fit the retained matrix dimensions. Inspect the roster or request fewer components.");
        if (a.droppedForScale>0) warnings.add("Scaling removed "+a.droppedForScale+
                " selected feature rows with sample variance below 1e-8. See loadings.tsv for retained features.");
        if (a.totalVariance==0) warnings.add("All retained genes are constant. Variance percentages are undefined. "
                +"Check feature selection before interpreting coordinates.");
        var fit=ScaterPca.fit(a,k,solver);
        write(work,a,fit);
        m.put("genes_in_assay",genes.size()); m.put("cells",cells.size()); m.put("selected_features",a.features.size());
        m.put("realized_components",k); m.put("scale",scale); m.put("filtered_for_scaling",a.droppedForScale);
        m.put("solver",fit.solver()); m.put("covariance_products",fit.products());
        m.put("maximum_relative_covariance_residual",fit.maxRelativeResidual());
        m.put("total_selected_sample_variance",a.totalVariance);
    }

    private static void write(Path work,ScaterAssay a,ScaterPca.Fit fit) throws IOException {
        int k=fit.variances().length;
        String[] names=new String[k];
        for (int j=0;j<k;j++) names[j]="PC"+(j+1);
        double[][] rotation=fit.rotation();
        double[] centerProjection=new double[k];
        try (var out=Files.newBufferedWriter(work.resolve("loadings.tsv"))) {
            out.write("feature\t"+String.join("\t",names)+"\n");
            for (int f=0;f<a.features.size();f++) {
                out.write(a.features.get(f));
                for (int j=0;j<k;j++) {
                    double loading=rotation[f][j];
                    out.write('\t'); out.write(Double.toString(loading));
                    centerProjection[j]+=a.offset[f]*loading;
                }
                out.write('\n');
            }
        }
        try (var out=Files.newBufferedWriter(work.resolve("embedding.tsv"))) {
            out.write("cell\t"+String.join("\t",names)+"\n");
            double[] scores=new double[k];
            for (int c=0;c<a.cells.size();c++) {
                for (int j=0;j<k;j++) scores[j]=-centerProjection[j];
                for (int i=a.start[c];i<a.start[c+1];i++) {
                    double value=a.values[i]; double[] load=rotation[a.index[i]];
                    for (int j=0;j<k;j++) scores[j]+=value*load[j];
                }
                out.write(a.cells.get(c));
                for (double score:scores) {
                    if (!Double.isFinite(score)) throw new IOException("Nonfinite projected score. Check the assay's numerical scale");
                    out.write('\t'); out.write(Double.toString(score));
                }
                out.write('\n');
            }
        }
        try (var out=Files.newBufferedWriter(work.resolve("variance.tsv"))) {
            out.write("component\tvariance_explained\tpercent_variance\n");
            for (int j=0;j<k;j++) out.write(names[j]+"\t"+fit.variances()[j]+"\t"+
                    (a.totalVariance==0 ? "NaN" : Double.toString(100*(fit.variances()[j]/a.totalVariance)))+"\n");
        }
    }
}
