/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VisiumInputs.*;

final class VisiumMatrixCli {
    private VisiumMatrixCli() {}
    private static final Set<String> KEYS=Set.of("matrix","features","barcodes","positions","scalefactors","input-state","assay",
            "feature-list","probe-set","min-counts","min-features","reported-version","out");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    visium-matrix --matrix MATRIX.mtx.gz --features FEATURES.tsv.gz --barcodes BARCODES.tsv.gz
                      --positions TISSUE_POSITIONS.csv --scalefactors SCALEFACTORS.json --out NEW_DIR
                      --input-state raw|filtered --assay polya|probe
                      [--feature-list GENE_IDS.txt | --probe-set PROBES.csv] [--min-counts 0] [--min-features 0]
                      [--reported-version VERSION]
                    Processes classic Visium gene-expression matrices from an existing count run.
                    Raw probe-based data require the included gene IDs or a probe reference CSV.
                    Outputs include a filtered 10x MEX, spot coordinates and QC, and per-gene count summaries.
                    """);
            return 0;
        }
        try {
            var cfg=options(args,KEYS);
            int[] status={0};
            transaction(cfg,"visium-matrix",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                String notes;
                try {
                    notes=analyze(cfg,work,manifest);
                    Files.move(work,dir.resolve("results"));
                } catch (IOException | IllegalArgumentException | ArithmeticException failure) {
                    status[0]=2;
                    notes=failure.getMessage()+"\n\nCheck the matrix, feature IDs, barcodes and spatial files against the same capture area, input state and assay, then rerun in a fresh directory.\n";
                } finally {
                    if (Files.exists(work)) try (var entries=Files.walk(work)) {
                        for (Path p : entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                String state=status[0]==0?"completed":"failed";
                manifest.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),FastpJson.json(Map.of("status",state,"exit",status[0])));
                Files.writeString(dir.resolve("WARNINGS.md"),"# VISIUM MATRIX "+state.toUpperCase(Locale.ROOT)+"\n\n"+notes);
            });
            Path dest=Path.of(cfg.get("out")).toAbsolutePath();
            err.println("VISIUM MATRIX: read "+dest.resolve("WARNINGS.md"));
            if (status[0]==0) out.println("Visium matrix results: "+dest.resolve("results"));
            return status[0];
        } catch (Exception failure) {err.println("VISIUM MATRIX FAILED: "+failure.getMessage());return 2;}
    }

    private static String analyze(Map<String,String> o,Path dir,Map<String,Object> manifest) throws IOException {
        String state=required(o,"input-state"),assay=required(o,"assay");
        if (!Set.of("raw","filtered").contains(state) || !Set.of("polya","probe").contains(assay))
            throw new IOException("Specify --input-state raw or filtered and --assay polya or probe");
        boolean panel=state.equals("raw") && assay.equals("probe");
        int lists=(o.containsKey("feature-list")?1:0)+(o.containsKey("probe-set")?1:0);
        if (lists!=(panel?1:0)) throw new IOException("Raw probe-based input needs exactly one --feature-list or --probe-set. Other profiles use their supplied features.");
        int minGenes=integer(o,"min-features",0,0,Integer.MAX_VALUE);
        long minCounts=Long.parseLong(o.getOrDefault("min-counts","0"));
        if (minCounts<0) throw new IOException("--min-counts must be nonnegative");
        Map<String,String> hashes=new TreeMap<>();
        for (String key : List.of("matrix","features","barcodes","positions","scalefactors","feature-list","probe-set")) {
            if (o.containsKey(key)) hashes.put(key,hash(Path.of(o.get(key))));
        }
        manifest.put("input_sha256",hashes);
        Path matrix=Path.of(required(o,"matrix"));
        var genes=features(Path.of(required(o,"features")));
        var cells=labels(Path.of(required(o,"barcodes")));
        var coords=positions(Path.of(required(o,"positions")));
        var scale=scale(Path.of(required(o,"scalefactors")));
        Set<String> included=panel ? (o.containsKey("probe-set") ? probeGenes(Path.of(o.get("probe-set"))) :
                new HashSet<>(labels(Path.of(o.get("feature-list"))))) : Set.of();
        int[] rowIndex=new int[genes.size()],colIndex=new int[cells.size()];
        int keepGenes=0;
        for (int g=0;g<genes.size();g++) {
            if (!genes.get(g).type().equals("Gene Expression")) throw new IOException("Only Gene Expression features are supported in this profile");
            if (!panel || included.contains(genes.get(g).id())) rowIndex[g]=++keepGenes;
        }
        if (panel && keepGenes!=included.size()) throw new IOException("Included gene IDs absent from the raw feature reference. Check transcriptome build and probe panel.");
        for (String cell : cells) {
            var pos=coords.get(cell);
            if (pos==null) throw new IOException("No position for matrix barcode "+cell);
            if (state.equals("filtered") && !pos.tissue()) throw new IOException("Filtered input contains an off-tissue barcode: "+cell);
        }
        long[] counts=new long[cells.size()];int[] detected=new int[cells.size()];
        BitSet[] seen=new BitSet[cells.size()];
        var header=scan(matrix,genes.size(),cells.size(),(g,c,v)->{
            if (seen[c]==null) seen[c]=new BitSet();
            if (seen[c].get(g)) throw new IOException("Repeated matrix coordinate at "+(g+1)+","+(c+1));
            seen[c].set(g);
            if (rowIndex[g]>0) {counts[c]=Math.addExact(counts[c],v);detected[c]++;}
        });
        long nnz=0;int retained=0;
        long[] sorted=new long[cells.size()];int tissue=0;
        try (var spot=Files.newBufferedWriter(dir.resolve("spots.tsv"))) {
            spot.write("barcode\tin_tissue\tarray_row\tarray_col\tpxl_row_in_fullres\tpxl_col_in_fullres\thires_y\thires_x\tlowres_y\tlowres_x\tumi\tfeatures_detected\tretained\n");
            for (int c=0;c<cells.size();c++) {
                String id=cells.get(c);var p=coords.get(id);
                if (p.tissue()) tissue++;
                boolean keep=p.tissue() && counts[c]>=minCounts && detected[c]>=minGenes;
                if (keep) {sorted[retained]=counts[c];colIndex[c]=++retained;nnz+=detected[c];}
                spot.write(id+"\t"+(p.tissue()?1:0)+"\t"+p.row()+"\t"+p.col()+"\t"+p.y()+"\t"+p.x()+"\t"+
                        p.y()*scale.hires()+"\t"+p.x()*scale.hires()+"\t"+p.y()*scale.lowres()+"\t"+p.x()*scale.lowres()+
                        "\t"+counts[c]+"\t"+detected[c]+"\t"+keep+"\n");
            }
        }
        Arrays.sort(sorted,0,retained);
        double median=retained==0?0:0.5*sorted[(retained-1)/2]+0.5*sorted[retained/2];
        boolean normalized=retained>0;
        long[] geneCounts=new long[genes.size()];int[] geneSpots=new int[genes.size()];double[] fractions=new double[genes.size()];
        var mex=Files.createDirectory(dir.resolve("filtered_feature_bc_matrix"));
        try (var f=zipped(mex.resolve("features.tsv.gz"));var b=zipped(mex.resolve("barcodes.tsv.gz"));var m=zipped(mex.resolve("matrix.mtx.gz"))) {
            for (int g=0;g<genes.size();g++) if (rowIndex[g]>0) {
                var gene=genes.get(g);f.write(gene.id()+"\t"+gene.name()+"\t"+gene.type()+"\n");
            }
            for (int c=0;c<cells.size();c++) if (colIndex[c]>0) b.write(cells.get(c)+"\n");
            m.write("%%MatrixMarket matrix coordinate integer general\n"+keepGenes+" "+retained+" "+nnz+"\n");
            long[] written={0};
            scan(matrix,genes.size(),cells.size(),(g,c,v)->{
                if (rowIndex[g]==0 || colIndex[c]==0) return;
                geneCounts[g]=Math.addExact(geneCounts[g],v);geneSpots[g]++;written[0]++;
                fractions[g]+=(double)v/counts[c];
                m.write(rowIndex[g]+" "+colIndex[c]+" "+v+"\n");
            });
            if (written[0]!=nnz) throw new IOException("Output count changed between matrix passes");
        }
        if (!hash(matrix).equals(hashes.get("matrix"))) throw new IOException("The count matrix changed during processing");
        try (var f=Files.newBufferedWriter(dir.resolve("feature-summary.tsv"))) {
            f.write("feature_id\tfeature_name\tumi\tbarcodes_detected\tmedian_normalized_average_counts\n");
            for (int g=0;g<genes.size();g++) if (rowIndex[g]>0) {
                var gene=genes.get(g);
                f.write(gene.id()+"\t"+gene.name()+"\t"+geneCounts[g]+"\t"+geneSpots[g]+"\t"+
                        (normalized?Double.toString(median*(fractions[g]/retained)):"")+"\n");
            }
        }
        String version=header.version();
        var info=new LinkedHashMap<String,Object>();
        info.put("input_version",version); info.put("reported_version",o.get("reported-version"));info.put("raw_features_in_input",genes.size());
        info.put("matrix_barcodes",cells.size());info.put("spatial_barcodes",coords.size());info.put("tissue_barcodes_in_matrix",tissue);
        info.put("selected_features",keepGenes);info.put("retained_spots",retained);info.put("input_entries",header.entries());info.put("output_entries",nnz);
        info.put("median_umi",retained==0?null:median);
        Files.writeString(dir.resolve("summary.json"),FastpJson.json(info)+"\n");
        var note=new StringBuilder("This command starts from deposited counts and recorded tissue calls. FASTQ alignment, image registration, and tissue detection require Space Ranger.\n");
        if (o.containsKey("reported-version") && !version.equals("spaceranger-"+o.get("reported-version")) && !version.equals(o.get("reported-version")))
            note.append("\nVERSION CHECK: reported ").append(o.get("reported-version")).append(", MEX metadata ").append(version.isEmpty()?"unavailable":version)
                .append(". Keep both attributions and confirm the producing run before edition-specific interpretation.\n");
        if (!normalized) note.append("\nNo spots passed selection. Median-normalized averages are undefined. Check thresholds and tissue calls.\n");
        else if (sorted[0]==0) note.append("\nThe retained matrix contains zero-UMI spots. They contribute zero expression and remain in the median and mean denominators.\n");
        if (tissue!=retained) note.append("\nSpot QC removed ").append(tissue-retained).append(" on-tissue barcodes. See spots.tsv for each decision.\n");
        return note.toString();
    }
}
