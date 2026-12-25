/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.cli.SeuratTransfer.Matrix;
import org.jlinalg.singlecell.SeuratMultiIntegration;
import org.jlinalg.singlecell.SeuratSctIntegration;
import org.jlinalg.singlecell.SeuratMultiIntegration.*;
import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.jlinalg.singlecell.SeuratTransferWeights.Neighbor;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** All-pairs or fixed-reference correction of normalized expression and SCT residuals. */
final class SeuratMultiCli {
    private SeuratMultiCli() {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts=FollowupSupport.options(args,Set.of("datasets","features","dims","k-anchor","k-score",
                "normalization","reduction","k-filter","max-features","reference-index","panel-only",
                "l2","anchors","tree","preserve-order","neighbors","k-weight","sd-weight","out"));
        return VariantScoreAnalysis.execute("seurat-groups","integrate-many",opts,out,err,
                (dir,meta,warnings)->analyze(opts,dir,meta,warnings));
    }

    private static CSVParser table(Pin pin,String... header) throws IOException {
        CSVParser parser=open(pin.path(),TSV,header);
        if (!parser.getHeaderNames().equals(List.of(header))) {
            parser.close();
            throw new IOException("Use exactly these columns in order: "+String.join(", ",header));
        }
        return parser;
    }

    private static int[][] tree(Pin pin) throws IOException {
        if (pin==null) return null;
        var list=new ArrayList<int[]>();
        try (var t=table(pin,"left","right")) {
            for (CSVRecord row : t) {
                try {
                    list.add(new int[]{Integer.parseInt(field(row,"left")),Integer.parseInt(field(row,"right"))});
                } catch (NumberFormatException e) {
                    throw new IOException("Check integer merge indices at row "+row.getRecordNumber());
                }
            }
        }
        return list.toArray(int[][]::new);
    }

    private static Anchor[] anchors(Pin pin, Map<String,Integer> cells) throws IOException {
        if (pin==null) return null;
        var list=new ArrayList<Anchor>();
        try (var t=table(pin,"cell1","cell2","score")) {
            for (CSVRecord row : t) {
                Integer i=cells.get(field(row,"cell1")), j=cells.get(field(row,"cell2"));
                if (i==null || j==null) throw new IOException("Unknown cell in anchor row "+row.getRecordNumber());
                list.add(new Anchor(i,j,number(field(row,"score"),"anchor score")));
            }
        }
        return list.toArray(Anchor[]::new);
    }

    // Ranks are streamed one merge at a time. Different steps may use the same
    // cell on different branches. An endpoint must be in this step's query.
    private static Neighbor[][] readRanks(Iterator<CSVRecord> input,List<String> cells,
                                          int step,int[] query,int k) throws IOException {
        Map<String,Integer> index=new HashMap<>();
        for (int i=0;i<query.length;i++) index.put(cells.get(query[i]),i);
        Neighbor[][] ranks=new Neighbor[query.length][k];
        for (int i=0;i<query.length;i++) for (int j=0;j<k;j++) {
            if (!input.hasNext()) throw new IOException("Missing neighbor rows for merge "+step);
            var row=input.next();
            Integer endpoint=index.get(field(row,"anchor_query"));
            if (positive(field(row,"step"),"step")!=step || positive(field(row,"rank"),"rank")!=j+1
                    || !field(row,"cell").equals(cells.get(query[i])) || endpoint==null)
                throw new IOException("Check merge, query-cell order, rank and endpoint at neighbor row "+row.getRecordNumber());
            ranks[i][j]=new Neighbor(endpoint,number(field(row,"distance"),"neighbor distance"));
        }
        return ranks;
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean external=opts.containsKey("anchors"), replay=opts.containsKey("neighbors");
        String normalization=opts.getOrDefault("normalization","log");
        String reduction=opts.getOrDefault("reduction","rpca");
        if (!Set.of("log","sct").contains(normalization) || !Set.of("rpca","cca").contains(reduction))
            throw new IOException("Choose --normalization log or sct and --reduction rpca or cca");
        boolean sct=normalization.equals("sct"), cca=reduction.equals("cca");
        boolean panelOnly=FollowupSupport.bool(opts,"panel-only",false);
        if (opts.containsKey("panel-only") && (!sct || !opts.containsKey("features")))
            throw new IOException("Use --panel-only with --normalization sct and --features");
        if (cca && !sct) throw new IOException("CCA requires --normalization sct and prepared residuals");
        if (!cca && (opts.containsKey("k-filter") || opts.containsKey("max-features")))
            throw new IOException("Use --k-filter and --max-features only with --reduction cca");
        int filter=cca ? FollowupSupport.integer(opts,"k-filter",200,0,Integer.MAX_VALUE) : 0;
        if (filter==0 && opts.containsKey("max-features"))
            throw new IOException("Remove --max-features when anchor filtering is off");
        int ref=opts.containsKey("reference-index") ?
                FollowupSupport.integer(opts,"reference-index",1,1,Integer.MAX_VALUE) : 0;
        if (ref>0 && (opts.containsKey("tree") || opts.containsKey("preserve-order")))
            throw new IOException("Fixed reference mapping requires no --tree or --preserve-order");
        var profile=new Profile(sct,cca,ref,filter,FollowupSupport.integer(opts,"max-features",200,1,Integer.MAX_VALUE));
        boolean preserve=FollowupSupport.bool(opts,"preserve-order",false);
        if (external) for (String key : List.of("k-anchor","k-score","l2","reduction"))
            if (opts.containsKey(key)) throw new IOException("Remove --"+key+" when supplying anchors");
        if (replay && (!external || (ref==0 && (!preserve || !opts.containsKey("tree"))) ||
                (opts.containsKey("features") && !panelOnly) || opts.containsKey("dims")))
            throw new IOException("Use --neighbors with --anchors and either --reference-index or --tree with --preserve-order true. Omit --dims and use --features only with --panel-only true");
        var pins=new LinkedHashMap<String,Pin>();
        for (String key : List.of("datasets","features","tree","anchors","neighbors"))
            if (key.equals("datasets") || opts.containsKey(key)) pins.put(key,input(opts,key));
        var datasets=new ArrayList<String>();
        var matrices=new ArrayList<double[][]>();
        var index=new LinkedHashMap<String,Integer>();
        List<String> header=null;
        Pin list=pins.get("datasets");
        try (var t=table(list,"dataset","file")) {
            for (CSVRecord row : t) {
                String name=field(row,"dataset");
                if (datasets.contains(name) || !name.strip().equals(name) || name.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Use unique, unpadded dataset names at row "+row.getRecordNumber());
                Path path=list.path().getParent().resolve(field(row,"file")).normalize();
                String key="matrix_"+(datasets.size()+1);
                Matrix m;
                if (sct && Files.isDirectory(path)) {
                    m=SeuratSctMatrix.read(path,key,pins);
                } else {
                    var file=Pin.read(path);
                    for (Pin existing : pins.values()) if (Files.isSameFile(existing.path(),file.path()))
                        throw new IOException("Use a separate matrix for dataset "+name);
                    pins.put(key,file);
                    m=SeuratTransfer.matrix(file);
                }
                if (panelOnly) {
                    int[] chosen=SeuratIntegrate.selected(pins.get("features"),m.header());
                    var names=new ArrayList<String>();
                    names.add("cell");
                    for (int j : chosen) names.add(m.header().get(j+1));
                    double[][] subset=new double[m.ids().size()][chosen.length];
                    for (int i=0; i<subset.length; i++)
                        for (int j=0; j<chosen.length; j++) subset[i][j]=m.data()[i][chosen[j]];
                    m=new Matrix(m.ids(),List.copyOf(names),subset);
                }
                if (header==null) header=m.header();
                if (!m.header().equals(header)) throw new IOException("Match ordered gene columns for dataset "+name);
                for (String id : m.ids()) if (index.putIfAbsent(id,index.size())!=null)
                    throw new IOException("Repeated cell ID "+id+". Prefix barcodes with dataset IDs");
                datasets.add(name);
                matrices.add(m.data());
            }
        }
        if (datasets.size()<2) throw new IOException("Supply at least two datasets in --datasets");
        var cells=List.copyOf(index.keySet());
        var data=matrices.toArray(double[][][]::new);
        var features=SeuratIntegrate.selected(pins.get("features"),header);
        var inputTree=tree(pins.get("tree"));
        var inputAnchors=anchors(pins.get("anchors"),index);
        Settings s=new Settings(FollowupSupport.integer(opts,"dims",30,1,Integer.MAX_VALUE),
                FollowupSupport.integer(opts,"k-anchor",5,1,Integer.MAX_VALUE),
                FollowupSupport.integer(opts,"k-score",30,1,Integer.MAX_VALUE),
                FollowupSupport.bool(opts,"l2",true),FollowupSupport.integer(opts,"k-weight",100,2,Integer.MAX_VALUE),
                FollowupSupport.number(opts,"sd-weight",1),preserve);
        var result=runSteps(dir,cells,header,data,features,s,inputAnchors,inputTree,pins.get("neighbors"),warnings,profile);
        var hashes=new LinkedHashMap<String,String>();
        for (var item : pins.entrySet()) {
            item.getValue().check();
            hashes.put(item.getKey(),item.getValue().sha256());
        }
        meta.put("profile",sct ? "Seurat 5.6.0 prepared SCT residuals" : "Seurat 5.6.0 multi-object LogNormalize");
        meta.put("normalization",normalization);
        meta.put("panel_only",panelOnly);
        if (ref!=0) meta.put("reference_index",ref);
        if (cca) {
            meta.put("k_filter",filter);
            if (filter>0) meta.put("max_features",profile.maxFeatures());
            if (Arrays.stream(data).anyMatch(m->m.length<filter))
                warnings.add("CCA retained all candidate anchors before scoring for pairs smaller than k-filter. Review pair-counts.tsv.");
        }
        meta.put("input_sha256",hashes);
        meta.put("datasets",datasets);
        meta.put("cells",cells.size());
        meta.put("genes",header.size()-1);
        meta.put("anchor_source",external ? "supplied" : (ref==0 ? "all-pairs-" : "reference-")+reduction);
        meta.put("anchors",result.anchors().length);
        meta.put("tree_source",ref>0 ? "independent-queries" : inputTree==null ? "complete-linkage" : "supplied");
        meta.put("preserve_order",preserve);
        meta.put("weight_search",replay ? "supplied" : "joint-pca-exhaustive");
        meta.put("k_weight",s.kWeight());
        meta.put("sd_weight",s.sdWeight());
        if (!replay) meta.put("dims",s.dims());
        if (!external) {
            meta.put("k_anchor",s.kAnchor());
            meta.put("k_score",s.kScore());
            meta.put("l2",s.l2());
            if (result.features().length!=features.length)
                warnings.add("Excluded "+(features.length-result.features().length)+
                        " features constant in one or more inputs from PCA. All genes remain in integrated.tsv.");
        }
        warnings.add(replay ? "Verify the external step ranks and raw distances. Their search space is not reconstructed."
                : "Exact PCA and exhaustive search can differ from IRLBA and Annoy. Check steps.tsv and neighbors.tsv.");
        if (sct) warnings.add("Verify the SCT residual panel and original fit for each dataset. Use scale-data.tsv for centered residuals and original counts for count models. Inspect anchors, mixing and marker preservation.");
        else warnings.add("Check the LogNormalize inputs, tree direction, cell mixing and marker preservation. "+
                "Corrections can be negative. Use original counts for count models.");
        write(dir,datasets,cells,header,data,result,replay);
        if (sct) {
            double[][] scaled=SeuratSctIntegration.scaleData(result.integrated());
            try (var table=output(dir,"scale-data.tsv",header.toArray(String[]::new))) {
                for (int i=0;i<cells.size();i++) table.printRecord(SeuratIntegrate.row(cells.get(i),scaled[i]));
            }
        }
    }

    private static Result runSteps(Path dir,List<String> cells,List<String> header,double[][][] data,
                                   int[] features,Settings s,Anchor[] pairs,int[][] tree,Pin replay,
                                   List<String> warnings,Profile profile) throws IOException {
        try (var input=replay==null ? null : table(replay,"step","cell","rank","anchor_query","distance");
             var steps=output(dir,"steps.tsv","step","reference_cells","query_cells","anchors",
                     "anchor_endpoints","k_weight","positive_weights","pca_features");
             var pcs=output(dir,"step-features.tsv","step","feature");
             var ranks=output(dir,"neighbors.tsv","step","cell","rank","anchor_query","distance");
             var weights=output(dir,"weights.tsv","step","cell","reference_cell","query_cell","weight")) {
            var iterator=input==null ? null : input.iterator();
            Ranks supplied=input==null ? null : (step,query,k)->readRanks(iterator,cells,step,query,k);
            Result result=SeuratMultiIntegration.integrate(data,features,s,pairs,tree,supplied,step->{
                var w=step.weights();
                int n=step.number(), k=step.neighbors()[0].length;
                if (k<s.kWeight()) warnings.add("WARNING. Merge "+n+" lowered k-weight from "+
                        s.kWeight()+" to the available "+k+" anchor pairs. Review overlap.");
                steps.printRecord(n,step.reference().length,step.query().length,step.localAnchors().length,
                        Arrays.stream(step.localAnchors()).mapToInt(Anchor::query).distinct().count(),
                        k,w.rows().length,step.features().length);
                for (int j : step.features()) pcs.printRecord(n,header.get(j+1));
                for (int i=0;i<step.query().length;i++) {
                    String id=cells.get(step.query()[i]);
                    for (int j=0;j<k;j++) {
                        var hit=step.neighbors()[i][j];
                        ranks.printRecord(n,id,j+1,cells.get(step.query()[hit.query()]),hit.distance());
                    }
                    for (int p=w.pointers()[i];p<w.pointers()[i+1];p++) {
                        Anchor a=step.localAnchors()[w.rows()[p]];
                        weights.printRecord(n,id,cells.get(step.reference()[a.reference()]),
                                cells.get(step.query()[a.query()]),w.weights()[p]);
                    }
                }
            },profile);
            if (iterator!=null && iterator.hasNext()) throw new IOException("Extra rows in --neighbors");
            return result;
        }
    }

    private static void write(Path dir,List<String> datasets,List<String> cells,List<String> header,
                              double[][][] data,Result result,boolean replay) throws IOException {
        try (var sizes=output(dir,"datasets.tsv","index","dataset","cells");
             var pairCounts=output(dir,"pair-counts.tsv","dataset1","dataset2","pairs","similarity");
             var anchors=output(dir,"anchors.tsv","cell1","cell2","score");
             var features=output(dir,"features.tsv","feature","rank");
             var proposed=output(dir,"proposed-tree.tsv","left","right");
             var actual=output(dir,"tree.tsv","left","right");
             var integrated=output(dir,"integrated.tsv",header.toArray(String[]::new))) {
            for (int j=0;j<datasets.size();j++) {
                sizes.printRecord(j+1,datasets.get(j),data[j].length);
                for (int i=0;i<j;i++) {
                    int count=result.pairCounts()[i][j];
                    pairCounts.printRecord(datasets.get(i),datasets.get(j),count,
                            2.0*count/Math.min(data[i].length,data[j].length));
                }
            }
            for (Anchor a : result.anchors())
                anchors.printRecord(cells.get(a.reference()),cells.get(a.query()),a.score());
            if (!replay) for (int i=0;i<result.features().length;i++)
                features.printRecord(header.get(result.features()[i]+1),i+1);
            for (int[] row : result.proposed()) proposed.printRecord(row[0],row[1]);
            for (int[] row : result.tree()) actual.printRecord(row[0],row[1]);
            for (int i=0;i<cells.size();i++)
                integrated.printRecord(SeuratIntegrate.row(cells.get(i),result.integrated()[i]));
        }
    }
}
