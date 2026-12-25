/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.QtlEnrichment.Credible;
import org.jlinalg.cli.QtlEnrichment.Key;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** A rectangular, explicitly joined gene panel. No implicit zero effects for unmatched keys. */
final class QtlAnnotations {
    private static final String[] LABELS = {"vep_multi_gene","vep_single_gene","vep_promoter","enhancer",
            "tad","ctcf","splice","nmd"};
    private final Map<Key,Credible> sets;
    private final Map<Key,Map<String,Variant>> panel = new HashMap<>();
    private final Map<Key,DoubleSummaryStatistics> signals = new HashMap<>();
    private final List<Observation> rows = new ArrayList<>();
    private int missing, undefined;

    private record Observation(Key set, Key signal, int genes, double cv, double[] values) {}
    private record Variant(String info, boolean tad, Map<String,Double> afc) {}
    private record TissueGene(String tissue, String gene, String variant) {}

    QtlAnnotations(Map<Key,Credible> sets) { this.sets = sets; }

    void process(Path file, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        read(file);
        if (missing != 0) warnings.add(missing + " missing log2_aFC values. The numerator skips NA and the "
                + "denominator retains all PIPs. Review gene-effects.tsv and supply measured values where possible.");
        try (var writer = output(dir,"gene-effects.tsv","tissue","cs_phenotype_id","egene_id","pip_sum",
                "signed_afc","abs_afc","any_effect","ctcf","enhancer","promoter","tad","splice","nmd","missing_afc")) {
            for (var entry : sets.entrySet()) summarize(entry.getKey(),entry.getValue(),writer);
        }
        if (undefined > 0) warnings.add(undefined + " sets have undefined aFC CV. Only finite set CVs contribute "
                + "to signal means. Signals with no finite CV are excluded. Check missing or cancelling effects.");
        manifest.put("missing_afc",missing);
        manifest.put("undefined_cv",undefined);
        regress(dir,warnings);
    }

    private void read(Path file) throws IOException {
        Map<String,String> effects = new HashMap<>();
        Map<TissueGene,Double> afcs = new HashMap<>();
        try (var table = open(file,"tissue","phenotype_id","cs_id","variant_id","egene_id",
                "vep_info","qtl_in_tad","log2_aFC")) {
            for (var row : table) {
                int index = positive(field(row,"cs_id"),"cs_id");
                Key key = new Key(field(row,"tissue"),field(row,"phenotype_id") + "_cs_" + index);
                String variant = field(row,"variant_id"), gene = field(row,"egene_id");
                Credible cs = sets.get(key);
                String where = " at panel record " + row.getRecordNumber();
                if (cs == null || !cs.variants.containsKey(variant) || !Arrays.asList(cs.genes).contains(gene))
                    throw new IOException("Unmatched set, gene or variant" + where);
                boolean tad = switch (field(row,"qtl_in_tad")) {
                    case "1" -> true;
                    case "0" -> false;
                    default -> throw new IOException("Expected qtl_in_tad 0 or 1" + where);
                };
                String info = field(row,"vep_info");
                String previous = effects.putIfAbsent(variant,info);
                if (previous != null && !previous.equals(info))
                    throw new IOException("Conflicting VEP annotations for " + variant + where);
                if (previous == null) {
                    for (String effect : info.split(",",-1)) {
                        String[] fields = effect.split("\\|",-1);
                        if (fields.length < 2 || fields[1].isBlank())
                            throw new IOException("Expected a VEP consequence in field two" + where);
                    }
                }
                var byId = panel.computeIfAbsent(key,k -> new HashMap<>());
                var v = byId.computeIfAbsent(variant,k -> new Variant(effects.get(k),tad,new HashMap<>()));
                if (v.tad != tad) throw new IOException("Conflicting TAD indicators" + where);
                String raw = field(row,"log2_aFC");
                double value = raw.equals("NA") ? Double.NaN : number(raw,"log2_aFC");
                if (Double.isNaN(value)) missing++;
                if (v.afc.putIfAbsent(gene,value) != null) throw new IOException("Duplicate annotation" + where);
                Double old = afcs.putIfAbsent(new TissueGene(key.tissue(),gene,variant),value);
                if (old != null && !old.equals(value)) throw new IOException("Conflicting log2_aFC" + where);
            }
        }
    }

    private static final class Weighted {
        double signed, any, ctcf, enhancer, promoter, tad, splice, nmd;
        int missing;

        void add(Variant v, String gene, String bare, double pip) {
            double effect = v.afc.get(gene);
            if (Double.isNaN(effect)) missing++;
            else signed += effect * pip;
            if (v.tad) tad += pip;
            if (v.info.contains("CTCF_binding_site")) ctcf += pip;
            if (v.info.contains("enhancer")) enhancer += pip;
            if (v.info.contains("promoter")) promoter += pip;
            // The study tests literal membership anywhere in each comma-separated VEP record.
            boolean match = false, splicing = false, stop = false;
            for (String record : v.info.split(",")) {
                if (!record.contains(bare)) continue;
                String consequence = record.split("\\|",3)[1];
                match = true;
                splicing |= consequence.contains("splice");
                stop |= consequence.contains("stop_gained");
            }
            if (match) any += pip;
            if (splicing) splice += pip;
            if (stop) nmd += pip;
        }
    }

    private void summarize(Key key, Credible cs, VariantScoreAnalysis.TableWriter writer) throws IOException {
        var variants = panel.remove(key);
        if (variants == null || variants.size() != cs.variants.size()
                || variants.values().stream().anyMatch(v -> v.afc.size() != cs.genes.length))
            throw new IOException("Incomplete gene-by-variant panel for " + key);
        int hits = 0;
        double[] values = new double[LABELS.length];
        double mass = cs.mass;
        double[] absolute = new double[cs.genes.length];
        for (int i = 0; i < cs.genes.length; i++) {
            String gene = cs.genes[i], bare = gene.split("\\.",2)[0];
            var w = new Weighted();
            cs.variants.forEach((variant,pip) -> w.add(variants.get(variant),gene,bare,pip));
            absolute[i] = Math.abs(w.signed / mass);
            if (!Double.isFinite(absolute[i])) throw new IOException("aFC overflow for " + key);
            writer.printRecord(key.tissue(),key.id(),gene,mass,w.signed/mass,absolute[i],w.any/mass,
                    w.ctcf/mass,w.enhancer/mass,w.promoter/mass,w.tad/mass,w.splice/mass,w.nmd/mass,w.missing);
            if (w.any > 0) hits++;
            double[] raw = {w.promoter,w.enhancer,w.tad,w.ctcf,w.splice,w.nmd};
            for (int j = 0; j < raw.length; j++) values[j+2] = Math.max(values[j+2],raw[j]/mass);
        }
        values[0] = hits > 1 ? 1 : 0;
        values[1] = hits == 1 ? 1 : 0;
        double mean = Arrays.stream(absolute).average().orElseThrow();
        double squares = 0;
        for (double x : absolute) squares += (x-mean)*(x-mean);
        double cv = mean == 0 ? Double.NaN : Math.sqrt(squares/(absolute.length-1))/mean*100;
        if (mean != 0 && !Double.isFinite(cv)) throw new IOException("aFC CV overflow for " + key);
        Key signal = new Key(key.tissue(),cs.signal);
        var stats = signals.computeIfAbsent(signal,k -> new DoubleSummaryStatistics());
        if (Double.isFinite(cv)) stats.accept(cv);
        else undefined++;
        rows.add(new Observation(key,signal,cs.genes.length,cv,values));
    }

    private double signalCv(Observation row) {
        var stats = signals.get(row.signal);
        return stats.getCount() > 0 ? stats.getAverage() : Double.NaN;
    }

    private static Object show(double x) { return Double.isFinite(x) ? x : "NA"; }

    private void regress(Path dir, List<String> warnings) throws IOException {
        // Median over sets after the signal mean is merged back. Ties stay in the lower group.
        double[] sorted = rows.stream().mapToDouble(this::signalCv).filter(Double::isFinite).sorted().toArray();
        int n = sorted.length;
        double median = n == 0 ? Double.NaN : (sorted[(n-1)/2] + sorted[n/2])/2;
        try (var writer = output(dir,"observations.tsv","tissue","signal_id","cs_phenotype_id","num_genes",
                "cv_afc","signal_cv","median_cv","high","vep_multi_gene","vep_single_gene","vep_promoter",
                "enhancer","tad","ctcf","splice","nmd")) {
            for (var row : rows) {
                double cv = signalCv(row);
                double[] v = row.values;
                writer.printRecord(row.set.tissue(),row.signal.id(),row.set.id(),row.genes,show(row.cv),
                        show(cv),show(median),Double.isNaN(cv) ? "NA" : cv > median ? "1" : "0",
                        v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7]);
            }
        }
        try (var writer = output(dir,"enrichment.tsv","annotation","reason","high","low","high_pos","high_neg",
                "low_pos","low_neg","min_expected","beta","se","odds_ratio","ci_lower","ci_upper","p_value")) {
            for (int i = 0; i < LABELS.length; i++) {
                var data = new ArrayList<QtlEnrichmentFit.Input>();
                for (var row : rows) {
                    double cv = signalCv(row);
                    if (Double.isFinite(cv)) data.add(new QtlEnrichmentFit.Input(cv > median,row.genes,row.values[i]));
                }
                var r = QtlEnrichmentFit.fit(data);
                if (!r.reason().equals("success")) warnings.add("SKIPPED " + LABELS[i] + " (" + r.reason()
                        + "). Review group sizes, endpoint counts and model estimability. No estimate for this row.");
                writer.printRecord(LABELS[i],r.reason(),r.high(),r.low(),r.highPos(),r.highNeg(),r.lowPos(),
                        r.lowNeg(),show(r.minimum()),show(r.beta()),show(r.se()),show(r.odds()),show(r.lower()),
                        show(r.upper()),show(r.p()));
            }
        }
        warnings.add("Study-specific model. Screening counts only exact zeros and ones. Fractional responses "
                + "enter the logit fit. Each set contributes separately within a signal. P values are unadjusted.");
    }
}
