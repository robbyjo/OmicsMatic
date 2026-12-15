/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** The signed gene-profile bars and ANOVA significance artists in the R025 spatial thymus atlas. */
final class MatplotlibNativeConcordance {
    private MatplotlibNativeConcordance() {}
    static final Set<String> OPTIONS = Set.of("summary","out","profiles","group-a","group-b","markers");
    static final String HELP = """
            matplotlib spatial-concordance --summary TSV[.gz] --out NEW [--markers interaction|all]
              [--profiles TSV[.gz] --group-a NAME --group-b NAME]
              Summary columns: gene,cosine,interaction_p_adj,bin_p_adj,age_p_adj. The literal R025
              Figure 3f source-data header is also accepted. Supply already adjusted P values.
              Optional profiles: gene,sample,group,bin,expression. Their centered cosines replace the
              supplied bar heights; both scores are exported. Multiple spot rows per sample are allowed.
              Writes spatial-concordance.svg, bars.tsv, markers.tsv and (with profiles) profiles.tsv.
              Default draws the interaction markers described in the paper. All adds the two notebook rows.
            """;
    private static final List<String> CANON = List.of("gene","cosine","interaction_p_adj","bin_p_adj","age_p_adj");
    private static final List<String> STUDY = List.of("Gene","Cosine Similarity","Interaction_PR(>F)_corrected",
            "C(manual_bin_cma_v2)_PR(>F)_corrected","C(Age_group)_PR(>F)_corrected");
    record Gene(String name,double cosine,double interaction,double bin,double age) {}
    record Marker(String kind,double y,double p,double diameter) {}
    record Bar(Gene gene,int x,double cosine,double[] rgb,List<Marker> markers) {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var summary = Path.of(FollowupSupport.required(opts,"summary"));
        var genes = readSummary(summary);
        String mode = opts.getOrDefault("markers","interaction");
        if (!Set.of("interaction","all").contains(mode)) throw new IOException("Markers must be interaction or all");
        boolean profiles = opts.containsKey("profiles");
        if (profiles != opts.containsKey("group-a") || profiles != opts.containsKey("group-b"))
            throw new IOException("Supply --profiles, --group-a and --group-b together");
        var scores = profiles ? MatplotlibNativeProfiles.calculate(opts,genes,dir,warnings) : Map.<String,Double>of();
        var bars = new ArrayList<Bar>();
        int missing = 0;
        try (var bt = VariantScoreAnalysis.output(dir,"bars.tsv","gene","x","left","width","bottom",
                    "height","reported_cosine","red","green","blue","color");
             var mt = VariantScoreAnalysis.output(dir,"markers.tsv","gene","effect","x","y",
                    "adjusted_p","marker_diameter_pt","status")) {
            for (Gene gene : genes) {
                int x = bars.size();
                double value = profiles ? scores.get(gene.name) : gene.cosine;
                double[] rgb = MatplotlibNativeFigure.coolwarm(value);
                bt.printRecord(gene.name,x,x-0.4,0.8,0,value,gene.cosine,rgb[0],rgb[1],rgb[2],
                        MatplotlibNativeFigure.hex(rgb));
                var ms = new ArrayList<Marker>();
                ms.add(marker("interaction",0,gene.interaction));
                if (mode.equals("all")) {
                    ms.add(marker("bin",-1.1,gene.bin));
                    ms.add(marker("age",-1.3,gene.age));
                }
                for (Marker m : ms) {
                    String status = Double.isNaN(m.p) ? "missing" : m.diameter>0 ? "drawn" : "above_cutoff";
                    if (Double.isNaN(m.p)) missing++;
                    mt.printRecord(gene.name,m.kind,x,m.y,Double.isNaN(m.p) ? "NA" : m.p,m.diameter,status);
                }
                bars.add(new Bar(gene,x,value,rgb,ms));
            }
        }
        if (missing>0) warnings.add(missing+" selected marker P values were missing. See markers.tsv.");
        MatplotlibNativeFigure.draw(dir.resolve("spatial-concordance.svg"),bars,mode.equals("all"));
        manifest.put("summary_sha256",FollowupSupport.hash(summary));
        manifest.put("genes",genes.size());
        manifest.put("markers",mode);
        manifest.put("score_source",profiles?"sample means, group/bin medians and centered cosine":"supplied summary");
        if (profiles) manifest.put("profiles_sha256",FollowupSupport.hash(Path.of(opts.get("profiles"))));
    }

    static Marker marker(String kind,double y,double p) {
        double area = p <= 0.001 ? 100 : p <= 0.01 ? 75 : p <= 0.05 ? 50 : 0;
        return new Marker(kind,y,p,Math.sqrt(area));
    }

    private static List<Gene> readSummary(Path file) throws IOException {
        var genes = new ArrayList<Gene>();
        var names = new HashSet<String>();
        try (var t = IntogenTables.open(file,List.of())) {
            var headers = t.getHeaderMap().keySet();
            var cols = headers.containsAll(CANON) ? CANON : STUDY;
            if (!headers.containsAll(cols)) throw new IOException("Summary needs columns "+CANON+" or the five R025 Table 5 fields");
            for (var r : t) {
                if (!r.isConsistent()) throw new IOException("Ragged summary record "+r.getRecordNumber());
                String name = r.get(cols.get(0));
                if (name.isBlank() || !names.add(name)) throw new IOException("Missing or duplicate gene at summary record "+r.getRecordNumber());
                double s = VariantScoreAnalysis.score(r.get(cols.get(1)));
                if (!Double.isFinite(s) || Math.abs(s)>1) throw new IOException("Cosine outside [-1,1] for "+name);
                double[] pv = new double[3];
                for (int k=0;k<3;k++) {
                    pv[k] = VariantScoreAnalysis.score(r.get(cols.get(k+2)));
                    if (pv[k]<0 || pv[k]>1) throw new IOException("Adjusted P outside [0,1] for "+name);
                }
                genes.add(new Gene(name,s,pv[0],pv[1],pv[2]));
            }
        }
        if (genes.isEmpty()) throw new IOException("Summary contains no genes");
        return genes;
    }
}
