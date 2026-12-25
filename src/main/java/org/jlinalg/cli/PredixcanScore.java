/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PredictDb;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Predict.py text repository semantics. Accumulate in input order, without a mean or intercept. */
final class PredixcanScore {
    private record Contribution(String gene, double weight) {}
    private static final class Variant {
        final String ref, alt;
        final List<Contribution> effects = new ArrayList<>();
        String inputRef = "NA", inputAlt = "NA", status = "ABSENT";
        int missing;
        Variant(PredictDb.Weight w) {
            ref = w.referenceAllele();
            alt = w.effectAllele();
        }
    }
    private static final class Gene {
        int weights, used;
        double[] values;
    }

    private final Map<String,Variant> variants = new LinkedHashMap<>();
    private final Map<String,Gene> genes = new LinkedHashMap<>();
    private final Map<String,Gene> covered = new LinkedHashMap<>();
    private final PredictDb.Model model;
    private final boolean skipPalindromic;
    private final int samples;
    private final long capacity;
    private int ambiguous;

    PredixcanScore(PredictDb.Model model, Set<String> selected, boolean skipPalindromic, int samples, long capacity)
            throws IOException {
        this.model = model;
        this.skipPalindromic = skipPalindromic;
        this.samples = samples;
        this.capacity = capacity;
        for (var weight : model.weights()) {
            String gene = weight.gene();
            if (selected != null && !selected.contains(gene)) continue;
            if (gene.equals("FID") || gene.equals("IID")) throw new IOException("Model gene conflicts with sample header " + gene);
            var v = variants.computeIfAbsent(weight.variant(), ignored -> new Variant(weight));
            v.effects.add(new Contribution(gene, weight.value()));
            genes.computeIfAbsent(gene, ignored -> new Gene()).weights++;
        }
        if (selected != null && !genes.keySet().equals(selected))
            throw new IOException("One or more requested gene IDs have no model weights. Match identifiers and versions exactly");
        if (genes.isEmpty()) throw new IOException("No model genes to predict");
    }

    Set<String> identifiers() { return Collections.unmodifiableSet(variants.keySet()); }

    static String complement(String bases) {
        var result = new StringBuilder();
        for (int i = 0; i < bases.length(); i++)
            result.append("TGCA".charAt("ACGT".indexOf(bases.charAt(i))));
        return result.toString();
    }

    // Match literal alleles before complements. Predict.py does not swap indels or reverse sequences.
    void accept(String id, String a0, String a1, double[] dosage) throws IOException {
        var v = variants.get(id);
        if (v == null) return;
        if (!v.status.equals("ABSENT")) throw new IOException("Duplicate model variant " + id + ". Resolve duplicates before prediction");
        if (!a0.matches("[ACGT]+") || !a1.matches("[ACGT]+") || a0.equals(a1))
            throw new IOException("Expected distinct uppercase alleles for " + id);
        if (dosage.length != samples) throw new IOException("Sample width differs for " + id);
        v.inputRef = a0;
        v.inputAlt = a1;
        boolean snp = a0.length() == 1 && a1.length() == 1;
        if (new StringBuilder(complement(a0)).reverse().toString().equals(a1)) {
            if (skipPalindromic) {
                v.status = "PALINDROMIC_SKIPPED";
                return;
            }
            ambiguous++;
        }
        boolean swap = false;
        if (a0.equals(v.ref) && a1.equals(v.alt)) v.status = "DIRECT";
        else if (snp && a1.equals(v.ref) && a0.equals(v.alt)) {
            v.status = "SWAPPED";
            swap = true;
        } else if (a0.equals(complement(v.ref)) && a1.equals(complement(v.alt))) v.status = "COMPLEMENT";
        else if (snp && a1.equals(complement(v.ref)) && a0.equals(complement(v.alt))) {
            v.status = "COMPLEMENT_SWAPPED";
            swap = true;
        } else {
            v.status = "MISMATCH";
            return;
        }
        for (var d : dosage) {
            if (Double.isNaN(d)) v.missing++;
            else if (!(d >= 0 && d <= 2)) throw new IOException("Dosage outside [0,2] for " + id);
        }
        for (var effect : v.effects) {
            Gene gene = genes.get(effect.gene());
            if (gene.values == null) {
                if ((covered.size() + 1L) * samples > capacity)
                    throw new VariantScoreAnalysis.Unavailable("Prediction matrix exceeds capacity. Split --genes into smaller lists or increase Java heap");
                gene.values = new double[samples];
                covered.put(effect.gene(), gene);
            }
            gene.used++;
            for (int i = 0; i < samples; i++) {
                double value = effect.weight() * (swap ? 2 - dosage[i] : dosage[i]);
                gene.values[i] += value;
                if (Double.isInfinite(gene.values[i])) throw new IOException("Nonfinite prediction for " + effect.gene());
            }
        }
    }

    void write(Path dir, List<PredixcanBgen.Sample> ids, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        if (covered.isEmpty()) throw new VariantScoreAnalysis.Unavailable(
                "No compatible variants. Verify the model key, build, alleles and palindromic filter");
        var counts = new TreeMap<String,Integer>();
        try (var table = output(dir, "variants.tsv", "variant", "model_ref", "model_effect", "input_a0", "input_a1",
                "status", "genes", "missing_dosages")) {
            for (var entry : variants.entrySet()) {
                var v = entry.getValue();
                counts.merge(v.status, 1, Integer::sum);
                table.printRecord(entry.getKey(), v.ref, v.alt, v.inputRef, v.inputAlt, v.status, v.effects.size(), v.missing);
            }
        }
        int partial = 0, annotations = 0;
        long missing = 0;
        try (var table = output(dir, "coverage.tsv", "gene", "model_variants", "used_variants", "status",
                "annotated_variants", "missing_predictions")) {
            for (var entry : genes.entrySet()) {
                var g = entry.getValue();
                var extra = model.extra().get(entry.getKey());
                if (extra == null || extra.annotatedSnps() != g.weights) annotations++;
                boolean full = g.used == g.weights;
                if (g.used > 0 && !full) partial++;
                int absent = 0;
                if (g.values != null) for (double x : g.values) if (Double.isNaN(x)) absent++;
                missing += absent;
                table.printRecord(entry.getKey(), g.weights, g.used,
                        g.used == 0 ? "NO_OVERLAP" : full ? "FULL" : "PARTIAL",
                        extra == null ? "NA" : Long.toString(extra.annotatedSnps()), g.used == 0 ? "NA" : Integer.toString(absent));
            }
        }
        var header = new ArrayList<>(List.of("FID", "IID"));
        header.addAll(covered.keySet());
        try (var table = output(dir, "predictions.tsv", header.toArray(String[]::new))) {
            var row = new Object[header.size()];
            for (int i = 0; i < samples; i++) {
                row[0] = ids.get(i).fid();
                row[1] = ids.get(i).iid();
                int column = 2;
                for (var gene : covered.values()) {
                    double x = gene.values[i];
                    row[column++] = Double.isNaN(x) ? "NA" : Double.toString(x);
                }
                table.printRecord(row);
            }
        }
        meta.put("samples", samples);
        meta.put("predicted_genes", covered.size());
        meta.put("variant_counts", counts);
        meta.put("missing_predictions", missing);
        if (partial > 0 || genes.size() != covered.size()) warnings.add("COVERAGE. " + partial + " genes are partial and "
                + (genes.size() - covered.size()) + " have no overlap. Check coverage.tsv and variants.tsv. "
                + "Partial scores use matching weights only. Genes without overlap have no prediction column.");
        if (annotations > 0) warnings.add("Check annotated versus actual variant counts for " + annotations
                + " genes in coverage.tsv. Actual weights determine coverage.");
        if (ambiguous > 0) warnings.add("Check strand orientation for " + ambiguous
                + " palindromic allele pairs or rerun with --skip-palindromic true.");
        if (missing > 0) warnings.add("MISSING. " + missing + " sample by gene predictions are NA. "
                + "Check missing dosages before downstream analysis.");
    }
}
