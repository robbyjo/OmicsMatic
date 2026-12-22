/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.DoubleStream;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Resolution of fitted sets. No-CS observations are distinct from singleton sets. */
final class ResolutionTable {
    private record Lead(String panel,String trait,String id) {}
    private record Stratum(String panel,String group) {}

    private static final class Members {
        final Set<String> ids = new HashSet<>();
        int min = Integer.MAX_VALUE, max = 0;
    }

    static final class Locus {
        final BigDecimal maf;
        final boolean absent;
        final Summary summary;
        final Map<String,Members> components = new LinkedHashMap<>();

        Locus(BigDecimal maf,boolean absent,Summary summary) {
            this.maf = maf;
            this.absent = absent;
            this.summary = summary;
            summary.loci++;
        }

        void add(String component,String variant,int bp,double pip,long row) throws IOException {
            Members m = components.computeIfAbsent(component,k -> new Members());
            if (!m.ids.add(variant)) throw new IOException("Repeated credible-set member at record " + row);
            m.min = Math.min(m.min,bp);
            m.max = Math.max(m.max,bp);
            summary.probabilities.add(pip);
        }
    }

    private static final List<String> SIZES = List.of("1","2","3–5","6–10","11–50",">50");
    private static final List<String> SPANS = List.of("0","0–1","1–10","10–100","≥100");

    static String stratum(BigDecimal maf) {
        int side = maf.compareTo(BigDecimal.valueOf(.01));
        return side<0 ? "Rare" : side>0 ? "Common" : "Boundary";
    }

    static int sizeBin(int n) {
        return n==1 ? 0 : n==2 ? 1 : n<=5 ? 2 : n<=10 ? 3 : n<=50 ? 4 : 5;
    }

    static int spanBin(int bp) {
        return bp==0 ? 0 : bp<1000 ? 1 : bp<10000 ? 2 : bp<100000 ? 3 : 4;
    }

    private static final class Summary {
        final DoubleStream.Builder probabilities = DoubleStream.builder();
        final long[] sizeCounts = new long[SIZES.size()], spanCounts = new long[SPANS.size()];
        int loci, missing, sets;
    }

    private final Map<Lead,Locus> loci = new LinkedHashMap<>();
    private final Map<Stratum,Summary> summaries = new LinkedHashMap<>();

    Locus locus(String panel,String trait,String lead,BigDecimal maf,String group,boolean absent,long row)
            throws IOException {
        var key = new Lead(panel,trait,lead);
        var existing = loci.get(key);
        if (existing!=null) {
            if (absent || existing.absent || maf.compareTo(existing.maf)!=0)
                throw new IOException("Repeated no-set locus, mixed missingness or inconsistent lead MAF at record " + row);
            return existing;
        }
        Summary summary = summaries.computeIfAbsent(new Stratum(panel,group),k -> new Summary());
        Locus result = new Locus(maf,absent,summary);
        loci.put(key,result);
        return result;
    }

    // R's default empirical quantile (type 7). Each credible-set membership has equal weight.
    private static double quantile(double[] sorted,double q) {
        double h = (sorted.length-1)*q;
        int j = (int)h;
        double fraction = h-j;
        if (fraction==0) return sorted[j];
        return (1-fraction)*sorted[j]+fraction*sorted[j+1];
    }

    void write(Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        int missing = 0, sets = 0, boundary = 0;
        try (var detail = output(dir,"sets.tsv","Set","trait","loci","Component","variant_loci","members",
                     "span_bp","status","size_group","span_group_kb");
             var stats = output(dir,"summary.tsv","Set","variant_loci","loci","no_cs","sets","members",
                     "singletons","multiple_at_same_position","median_pip");
             var bins = output(dir,"distribution.tsv","Set","variant_loci","measure","bin","count","sets","fraction");
             var qq = output(dir,"quantiles.tsv","Set","variant_loci","quantile","pip")) {
            for (var item : loci.entrySet()) {
                Lead key = item.getKey();
                Locus locus = item.getValue();
                Summary s = locus.summary;
                String group = stratum(locus.maf);
                if (group.equals("Boundary")) boundary++;
                if (locus.absent) {
                    detail.printRecord(key.panel,key.trait,key.id,"NA",group,0,"NA","NO_CS","NA","NA");
                    s.missing++;
                    missing++;
                    continue;
                }
                for (var component : locus.components.entrySet()) {
                    Members m = component.getValue();
                    int n = m.ids.size(), span = m.max-m.min;
                    int sizeBin = sizeBin(n), spanBin = spanBin(span);
                    detail.printRecord(key.panel,key.trait,key.id,component.getKey(),group,n,span,"OK",
                            SIZES.get(sizeBin),SPANS.get(spanBin));
                    s.sizeCounts[sizeBin]++;
                    s.spanCounts[spanBin]++;
                    s.sets++;
                    sets++;
                }
            }
            for (var item : summaries.entrySet()) {
                Stratum key = item.getKey();
                Summary s = item.getValue();
                double[] p = s.probabilities.build().sorted().toArray();
                stats.printRecord(key.panel,key.group,s.loci,s.missing,s.sets,p.length,s.sizeCounts[0],
                        s.spanCounts[0]-s.sizeCounts[0],p.length==0 ? "NA" : quantile(p,.5));
                for (int axis=0;axis<2;axis++) {
                    List<String> labels = axis==0 ? SIZES : SPANS;
                    long[] counts = axis==0 ? s.sizeCounts : s.spanCounts;
                    for (int i=0;i<counts.length;i++) {
                        bins.printRecord(key.panel,key.group,axis==0 ? "members" : "span_kb",labels.get(i),
                                counts[i],s.sets,s.sets==0 ? "NA" : (double)counts[i]/s.sets);
                    }
                }
                if (p.length>0) for (int i=10;i<=990;i++) {
                    double q = i/1000.;
                    qq.printRecord(key.panel,key.group,q,quantile(p,q));
                }
            }
        }
        manifest.put("panel_trait_loci",loci.size());
        manifest.put("credible_sets",sets);
        manifest.put("no_set_loci",missing);
        manifest.put("boundary_loci",boundary);
        manifest.put("panel_strata",summaries.size());
        if (missing>0) warnings.add("NO_CS for " + missing + " loci. Excluded from all credible-set distributions."
                + " Check fit diagnostics. The R038 size figure counts missing loci in bin 1.");
        if (boundary>0) warnings.add("Boundary for " + boundary + " loci at exactly 1% lead MAF."
                + " Compare separately because the study uses strict inequalities.");
        warnings.add("Confirm comparable fits, coverage, reference builds and panel definitions. Quantiles use all"
                + " member rows within a panel and lead-frequency group, including shared variants across sets."
                + " A zero span may contain several alleles at one position. See summary.tsv.");
    }
}
