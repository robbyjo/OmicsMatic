/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.stream.IntStream;
import org.jlinalg.cli.PlinkQcInputs.Id;
import org.jlinalg.genetics.GeneticPrincipalComponents;
import org.jlinalg.genetics.GeneticApproximatePca;
import org.jlinalg.genetics.GeneticPrincipalComponents.Limits;
import org.jlinalg.genetics.GeneticPrincipalComponents.Marker;
import org.jlinalg.genetics.GeneticPrincipalComponents.Missingness;
import org.jlinalg.genetics.GeneticPrincipalComponents.Model;
import org.jlinalg.genetics.GeneticPrincipalComponents.Options;
import org.jlinalg.genetics.GeneticPrincipalComponents.Projection;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;
import org.jlinalg.genetics.PlinkBedDataset;

/** Bind a bounded native PCA to the original BED axes of the admitted panel. */
final class PlinkPcaFit {
    private PlinkPcaFit() { }

    static List<Id> basis(PlinkPcaInputs.Prepared p) {
        // Membership is a set. Its iteration order need not be FAM order.
        return p.bed().samples().values().stream().filter(s -> p.basis().contains(s.staged()))
                .sorted(Comparator.comparingInt(PlinkQcInputs.Sample::ordinal))
                .map(PlinkQcInputs.Sample::staged).toList();
    }

    static Model fit(PlinkPcaInputs.Prepared p, Path prefix, PlinkGlmInputs.Bounds bounds,
                     int components, String missing, long maxProducts) throws Exception {
        Missingness mode = switch (missing) {
            case "pairwise" -> Missingness.PAIRWISE_COMPLETE;
            case "mean" -> Missingness.MEAN_IMPUTE;
            default -> throw new IOException("Choose --pca-missing pairwise or mean");
        };
        int n = p.basis().size();
        Limits limits = admit(p, bounds, n, components, maxProducts, true);
        List<Id> ids = basis(p);
        if (ids.size() != n) throw new IOException("PCA basis contains unknown staged samples");
        var data = load(p, prefix, bounds, ids, null);
        var defaults = Options.defaults(components, mode);
        var options = new Options(components, mode, defaults.relativeRankTolerance(),
                defaults.relativeBoundaryTolerance(), limits);
        return GeneticPrincipalComponents.fit(data.markers(), data.samples(), data.dosages(),
                IntStream.range(0, n).toArray(), data.frequencies(), options);
    }

    static Projection project(PlinkPcaInputs.Prepared p, Path prefix, PlinkGlmInputs.Bounds bounds,
                              Model model, List<Id> targets) throws Exception {
        Limits limits = admit(p, bounds, targets.size(), model.options().components(),
                model.options().limits().maximumPairProducts(), false);
        if (!model.basisSamples().equals(samples(p, basis(p))))
            throw new IOException("PCA projection basis differs from the fitted sample order");
        var data = load(p, prefix, bounds, targets, model);
        return model.project(data.markers(), data.samples(), data.dosages(), limits);
    }

    /** Check the solver's work/storage estimates before allocating the caller-owned dosage matrix. */
    private static Limits admit(PlinkPcaInputs.Prepared p, PlinkGlmInputs.Bounds bounds,
                                int n, int k, long maxProducts, boolean fitting) throws IOException {
        Limits cap = Limits.defaults();
        int m = p.panel().size();
        int samples = Math.min(bounds.samples(), cap.maximumSamples());
        int variants = Math.min(bounds.variants(), cap.maximumVariants());
        long cells = Math.min(bounds.cells(), cap.maximumInputCells());
        long products = Math.min(maxProducts, cap.maximumPairProducts());
        if (m < 1 || m > variants || n < 1 || n > samples || k < 1 || k > cap.maximumBasisSamples()
                || fitting && (n < 2 || n > cap.maximumBasisSamples() || k > n))
            throw new IOException("Reduce the native PCA panel, samples or component count to fit the declared bounds");
        // The dimension caps above bound each axis by 100,000. Use long throughout.
        long input = (long) m * n, square = (long) n * n;
        if (input > cells || input > Integer.MAX_VALUE || input * (fitting ? n : k) > products
                || fitting && (square > Integer.MAX_VALUE || square * n > cap.maximumEigenWork()))
            throw new IOException("Native PCA cell or work limit exceeded. Reduce the panel, basis or projection batch");
        long solver = fitting
                ? 8L * (input + 6L * square + 2L * m * k + 3L * n * k) + 128L * (m + n)
                : 16L * n * k + 128L * n;
        long caller = 8L * input + 64L * (m + n) + (p.bed().samples().size() + 3L) / 4;
        long storage = Math.min(bounds.retained(), Runtime.getRuntime().maxMemory()/2);
        if (solver > cap.maximumEstimatedBytes() || solver + caller > storage)
            throw new IOException("Native PCA storage limit exceeded. Check JVM heap and --maximum-retained-mib or reduce the panel, basis or projection batch");
        return new Limits(variants, samples, cap.maximumBasisSamples(), cells, products,
                cap.maximumEigenWork(), Math.min(cap.maximumEstimatedBytes(), storage - caller));
    }

    private record Data(List<Marker> markers, List<SampleId> samples, double[][] dosages,
                        double[] frequencies) { }

    private static List<SampleId> samples(PlinkPcaInputs.Prepared p, List<Id> ids) throws IOException {
        var result = new ArrayList<SampleId>(ids.size());
        var seen = new HashSet<Id>();
        for (Id id : ids) {
            var sample = p.bed().samples().get(id);
            if (sample == null || !seen.add(id)) throw new IOException("Unknown or duplicate PCA sample");
            result.add(new SampleId(sample.original().fid(), sample.original().iid()));
        }
        return result;
    }

    private static Data load(PlinkPcaInputs.Prepared p, Path prefix, PlinkGlmInputs.Bounds bounds,
                             List<Id> ids, Model model) throws IOException {
        return read(p,prefix,bounds,ids,model,(markers,samples,frequencies,reader) -> {
            double[][] dosages = new double[markers.size()][samples.size()];
            for (int i = 0; i < dosages.length; i++) reader.read(i,dosages[i]);
            return new Data(markers,samples,dosages,frequencies);
        });
    }

    static GeneticApproximatePca.Result approximate(PlinkPcaInputs.Prepared p, Path prefix,
            PlinkGlmInputs.Bounds bounds, int components, int seed, long products) throws IOException {
        List<Id> ordered = basis(p);
        if (ordered.size() != p.basis().size()) throw new IOException("PCA basis contains unknown staged samples");
        long bytes = Math.min(bounds.retained(), Runtime.getRuntime().maxMemory()/2);
        Limits limits = new Limits(bounds.variants(), bounds.samples(), bounds.samples(),
                bounds.cells(), products, products, bytes);
        var mode = Missingness.MEAN_IMPUTE;
        var defaults = Options.defaults(components, mode);
        var options = new Options(components, mode, defaults.relativeRankTolerance(),
                defaults.relativeBoundaryTolerance(), limits);
        return read(p,prefix,bounds,ordered,null,(markers,samples,frequencies,reader) ->
                GeneticApproximatePca.fit(markers,samples,frequencies,reader,seed,options));
    }

    @FunctionalInterface
    private interface Consumer<T> {
        T apply(List<Marker> markers, List<SampleId> samples, double[] frequencies,
                GeneticApproximatePca.Dosages reader) throws IOException;
    }

    /** All fits and projections bind to the same checked BIM, FAM and frequency order. */
    private static <T> T read(PlinkPcaInputs.Prepared p, Path prefix, PlinkGlmInputs.Bounds bounds,
                              List<Id> ids, Model model, Consumer<T> consumer) throws IOException {
        var prepared = p.bed();
        if (!prepared.prefix().toAbsolutePath().normalize().equals(prefix.toAbsolutePath().normalize())
                || Files.size(Path.of(prefix + ".bed")) > bounds.bed())
            throw new IOException("Check the original PCA BED prefix and --maximum-bed-mib");
        var sampleIds = samples(p, ids);
        int[] columns = ids.stream().mapToInt(id -> prepared.samples().get(id).ordinal()).toArray();
        var panel = new ArrayList<>(p.panel());
        var requested = new HashSet<String>();
        var markers = new ArrayList<Marker>(panel.size());
        double[] frequencies = new double[panel.size()];
        for (int i = 0; i < panel.size(); i++) {
            String id = panel.get(i);
            var v = prepared.variants().get(id);
            var counts = p.calls().get(id);
            if (v == null || !v.resolved() || !v.autosomal() || !prepared.initialVariants().contains(id)
                    || !requested.add(v.original()) || counts == null || !(counts.frequency() > 0 && counts.frequency() < 1))
                throw new IOException("PCA requires a unique admitted marker with a polymorphic reference frequency at row " + (i + 1));
            markers.add(new Marker(v.original(), v.a1(), v.a2()));
            frequencies[i] = counts.frequency();
        }
        if (model != null && (!model.markers().equals(markers)
                || !java.util.Arrays.equals(model.frequencies(), frequencies)))
            throw new IOException("PCA projection requires the exact fitted panel, allele orientation and frequencies");
        var limits = new PlinkBedDataset.Limits(bounds.samples(), bounds.variants(), panel.size(),
                bounds.metadata(), bounds.retained(), bounds.line());
        try (var bed = PlinkBedDataset.open(prefix, requested, limits)) {
            if (bed.samples().size() != prepared.samples().size() || bed.variantCount() != prepared.variants().size())
                throw new IOException("BED dimensions changed after PCA admission");
            int index = 0;
            for (var s : prepared.samples().values()) {
                var row = bed.samples().get(index);
                if (s.ordinal() != index || !s.original().fid().equals(row.familyId())
                        || !s.original().iid().equals(row.individualId()))
                    throw new IOException("FAM sample order or identity changed after PCA admission");
                index++;
            }
            var selected = bed.selectedVariants();
            for (int i = 0; i < panel.size(); i++) {
                var actual = selected.get(i);
                var v = prepared.variants().get(panel.get(i));
                if (actual.ordinal() != v.ordinal() || !actual.id().equals(v.original())
                        || !actual.chromosome().equals(v.chromosome()) || actual.position() != Long.parseLong(v.bp())
                        || !actual.allele1().equals(v.a1()) || !actual.allele2().equals(v.a2()))
                    throw new IOException("BIM order, locus or alleles changed for PCA marker " + v.original());
            }
            return consumer.apply(markers, sampleIds, frequencies, (marker, values) -> {
                byte[] row = bed.readPackedRow(selected.get(marker));
                for (int j = 0; j < columns.length; j++) {
                    int sample = columns[j];
                    int code = (row[sample / 4] >>> (2 * (sample % 4))) & 3;
                    // Original BIM A1 dosage. Never reorient to the minor allele.
                    values[j] = switch (code) {
                        case 0 -> 2;
                        case 2 -> 1;
                        case 3 -> 0;
                        default -> Double.NaN;
                    };
                }
            });
        }
    }
}
