/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.stats.NumpyRandomState;
import static org.jlinalg.cli.OncodriveFmlInputs.*;
import static org.jlinalg.cli.OncodriveFmlSampler.*;

/** Per-mutation functional impact test using the IntOGen v2023 arithmetic mean profile. */
final class OncodriveFml {
    private OncodriveFml() {}

    static final String HELP = """
        intogen fml --mutations TSV --elements TSV --scores FILE --reference FASTA --signature JSON
            --seed N [--sampling 100000] [--sampling-max 1000000] [--min-hits 10] [--chunk-millions 100] --out NEW
        Use one-based inclusive hg38 segments and a precomputed cohort signature. Supply unprefixed,
        headerless chromosome, position, REF, ALT, score rows in BGZF with .tbi for large score sets.
        See docs/literature/intogen/ONCODRIVEFML.md for exclusions and the OncodriveFML 2.4.0 profile.
        Inspect WARNINGS.md and elements.tsv before passing oncodrivefml.tsv.gz to intogen fit.
        """;

    static Map<String,Object> run(Map<String,String> o, Path products) throws IOException {
        long seed = Long.parseLong(FollowupSupport.required(o, "seed"));
        var master = new NumpyRandomState(seed);
        int initial = FollowupSupport.integer(o, "sampling", 100000, 1, Integer.MAX_VALUE);
        int maximum = FollowupSupport.integer(o, "sampling-max", 1000000, initial, Integer.MAX_VALUE);
        int minHits = FollowupSupport.integer(o, "min-hits", 10, 0, Integer.MAX_VALUE);
        int chunk = FollowupSupport.integer(o, "chunk-millions", 100, 1, Integer.MAX_VALUE);
        if (maximum < initial) throw new IOException("--sampling-max must be at least --sampling");
        var mutations = IntogenCli.file(o, "mutations");
        var elements = IntogenCli.file(o, "elements");
        var scores = IntogenCli.file(o, "scores");
        var reference = IntogenCli.file(o, "reference");
        double[] signature = SmRegions.signature(IntogenCli.file(o, "signature"));
        var warnings = new ArrayList<String>();
        var genes = OncodriveFmlInputs.read(mutations, elements, warnings);
        var jobs = new ArrayList<Job>();
        // Cohort ratios count each mapped input row once, including repeated observations.
        Set<Variant> variants = Collections.newSetFromMap(new IdentityHashMap<>());
        for (Gene gene : genes) {
            variants.addAll(gene.mutations());
            int value;
            do { value = master.nextInt(); } while (value == -1);
            jobs.add(new Job(gene, Integer.toUnsignedLong(value)));
        }
        long frameshifts = variants.stream().filter(v -> indel(v) && length(v) % 3 != 0).count();
        double fraction = variants.isEmpty() ? 0 : (double) frameshifts / variants.size();
        jobs.sort(Comparator.comparingInt(j -> -j.gene.mutations().size()));
        List<Row> rows = new ArrayList<>(), tested = new ArrayList<>();
        try (var fasta = new SmRegionsReference(reference); var table = new OncodriveFmlInputs(scores)) {
            // Build each gene's background lazily. Only pending sampling stages need to keep it.
            Iterable<Input> inputs = () -> jobs.stream().map(job -> {
                Row row = new Row(job);
                rows.add(row);
                try {
                    var background = table.scores(job.gene, fasta, warnings);
                    Input input = row.score(background, fasta, signature, fraction);
                    if (input != null) tested.add(row);
                    return input;
                } catch (IOException e) {
                    throw new UncheckedIOException(e);
                }
            }).filter(Objects::nonNull).iterator();
            List<Result> counts = OncodriveFmlSampler.run(inputs, master, initial, maximum, minHits, chunk);
            if (counts.size() != tested.size()) throw new IOException("Incomplete OncodriveFML simulation");
            for (int i = 0; i < counts.size(); i++) tested.get(i).finish(counts.get(i));
        } catch (UncheckedIOException e) {
            throw e.getCause();
        }

        List<Row> eligible = tested.stream().filter(r -> r.samples >= 2).toList();
        if (eligible.size() > 1) {
            adjust(eligible, 0);
            adjust(eligible, 1);
        }
        int corrected = eligible.size() > 1 ? eligible.size() : 0;
        if (tested.isEmpty()) warnings.add("No tested elements. The result has a header only. Check mutation mapping, score coverage and alleles before fitting.");
        if (tested.size() > corrected) warnings.add((tested.size() - corrected)
                + " rows have blank Q values. Both tails require at least two scored samples per gene and two eligible genes.");
        long missed = rows.stream().mapToLong(r -> r.job.gene.mutations().size() - r.mutations).sum();
        long repeated = rows.stream().mapToLong(r -> r.repeats).sum();
        long partial = rows.stream().mapToLong(r -> r.partial).sum();
        if (missed > 0) warnings.add("Excluded " + missed + " mapped observations including " + repeated
                + " repetitive indels. Check missing scores, alleles and genome build in elements.tsv.");
        if (partial > 0) warnings.add("Partly scored MNPs: " + partial
                + ". Recurrence uses the first maximum in the list of matched scores. Inspect score coverage.");
        warnings.add("P042 used IntOGen v2023. OncodriveFML 2.4.0 is a comparison release. The study's exact component version, seed, scores and cohort signature are unverified.");
        if (initial != 100000 || maximum != 1000000 || minHits != 10 || chunk != 100)
            warnings.add("Nondefault sampling settings. Retain the settings, seed and row order for comparisons.");
        write(products, rows, tested);
        Map<String,Object> info = new LinkedHashMap<>();
        info.put("source", "bbglab/oncodrivefml@e8005dbee07f35e1e62a02e06c34b4aa895acf03");
        info.put("profile", "IntOGen v2023 amean, indel max, supplied signature and scores");
        info.put("seed", seed);
        info.put("sampling", initial);
        info.put("sampling_max", maximum);
        info.put("sampling_min_obs", minHits);
        info.put("sampling_chunk_millions", chunk);
        info.put("mapped_mutations", variants.size());
        info.put("mapped_frameshifts", frameshifts);
        info.put("mapped_elements", genes.size());
        info.put("tested_elements", tested.size());
        info.put("bh_tests_per_tail", corrected);
        info.put("excluded_observations", missed);
        info.put("warnings", warnings);
        return info;
    }

    private record Job(Gene gene, long seed) {}
    private static int length(Variant v) { return Math.max(v.ref().length(), v.alt().length()); }
    private static boolean indel(Variant v) { return v.ref().equals("-") || v.alt().equals("-"); }

    private static double lookup(Map<Integer,List<Score>> scores, int pos, char ref, char alt) {
        for (Score s : scores.getOrDefault(pos, List.of())) {
            if (s.ref() == ref && s.alt() == alt) return s.value();
        }
        return Double.NaN;
    }

    private static final class Row {
        final Job job;
        int mutations, snps, mnps, indels, sites, samples, repeats, partial, alternatives;
        long draws, above, below;
        final double[] p = new double[2], q = {Double.NaN, Double.NaN};

        Row(Job job) { this.job = job; }

        Input score(Map<Integer,List<Score>> scores, SmRegionsReference fasta, double[] signature,
                    double fraction) throws IOException {
            Gene gene = job.gene;
            Set<String> donors = new HashSet<>();
            Set<Integer> positions = new HashSet<>();
            var observed = new double[gene.mutations().size()];
            // The mapper shares the same observation across overlapping intervals. For an MNP
            // a later occurrence sees the earlier chosen position and can update its score.
            Variant previousMnp = null;
            int previousPosition = 0, firstIndex = 0;
            for (Variant v : gene.mutations()) {
                int pos = v.position();
                double value;
                if (indel(v)) {
                    value = scoreIndel(v, scores, fasta);
                    if (Double.isNaN(value)) continue;
                    indels++;
                } else if (length(v) == 1) {
                    value = lookup(scores, pos, v.ref().charAt(0), v.alt().charAt(0));
                    if (Double.isNaN(value)) continue;
                    snps++;
                } else {
                    if (v == previousMnp) pos = previousPosition;
                    int matched = 0, best = 0;
                    value = Double.NEGATIVE_INFINITY;
                    for (int i = 0; i < length(v); i++) {
                        double x = lookup(scores, Math.addExact(pos, i), v.ref().charAt(i), v.alt().charAt(i));
                        if (Double.isNaN(x)) continue;
                        if (x > value) { value = x; best = matched; }
                        matched++;
                    }
                    if (matched == 0) {
                        if (v != previousMnp) continue;
                        value = observed[firstIndex];
                    } else {
                        if (matched < length(v)) partial++;
                        pos = Math.addExact(pos, best);
                        previousPosition = pos;
                    }
                    if (v != previousMnp) firstIndex = mutations;
                    else Arrays.fill(observed, firstIndex, mutations, value); // Hits for one input row are contiguous.
                    previousMnp = v;
                    mnps++;
                }
                donors.add(v.sample());
                positions.add(pos);
                observed[mutations++] = value;
            }
            samples = donors.size();
            sites = positions.size();
            alternatives = scores.values().stream().mapToInt(List::size).sum();
            if (mutations == 0) return null;
            // max treats any scored indel in this element as a substitution. Other elements
            // mix the cohort frameshift fraction uniformly over a second copy of the scores.
            double uniform = indels > 0 ? 0 : fraction;
            double weighted = 1 - uniform;
            int length = uniform > 0 && weighted > 0 ? Math.multiplyExact(alternatives, 2) : alternatives;
            double[] values = new double[length], probabilities = new double[length];
            int at = 0;
            double sum = 0;
            for (var group : scores.values()) for (var s : group) {
                values[at] = s.value();
                double w = SmRegions.weight(signature, s.change());
                probabilities[at++] = w;
                sum += w;
            }
            if (weighted > 0 && (!(sum > 0) || !Double.isFinite(sum)))
                throw new IOException("No finite positive signature mass for " + gene.id()
                        + ". Check genomic triplet orientation, FASTA and score coverage.");
            if (weighted > 0)
                for (int i = 0; i < alternatives; i++) probabilities[i] = probabilities[i] / sum * weighted;
            if (uniform > 0) {
                int offset = length - alternatives;
                if (offset != 0) System.arraycopy(values, 0, values, offset, alternatives);
                Arrays.fill(probabilities, offset, length, uniform / alternatives);
            }
            return new Input(gene.id(), job.seed, Arrays.copyOf(observed, mutations), values, probabilities);
        }

        private double scoreIndel(Variant v, Map<Integer,List<Score>> scores, SmRegionsReference fasta) throws IOException {
            boolean insertion = v.ref().equals("-");
            String sequence = insertion ? v.alt() : v.ref();
            int n = sequence.length();
            String window = fasta.bases(job.gene.chromosome(), v.position(), Math.addExact(v.position(), 7 * n - 1));
            // Python str.count counts non-overlapping matches in a 7n window.
            if (window.equals(sequence.repeat(7))) {
                repeats++;
                return Double.NaN;
            }
            String alternate = insertion ? sequence : window.substring(n, 2 * n);
            double best = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < n; i++) {
                double x = lookup(scores, v.position() + i, window.charAt(i), alternate.charAt(i));
                if (x > best) best = x;
            }
            return best == Double.NEGATIVE_INFINITY ? Double.NaN : best;
        }

        void finish(Result r) {
            draws = r.samples();
            above = r.positive();
            below = r.negative();
            p[0] = Math.max(1L, above) / (double)draws;
            p[1] = Math.max(1L, below) / (double)draws;
        }
    }

    private static void adjust(List<Row> eligible, int tail) {
        var order = new ArrayList<>(eligible);
        order.sort(Comparator.comparingDouble(row -> row.p[tail]));
        double best = 1;
        for (int i = order.size() - 1; i >= 0; i--) {
            Row row = order.get(i);
            best = Math.min(best, row.p[tail] / ((i + 1.0) / order.size()));
            row.q[tail] = best;
        }
    }

    private static String numeric(double x) { return Double.isNaN(x) ? "" : Double.toString(x); }

    private static void write(Path products, List<Row> rows, List<Row> tested) throws IOException {
        try (var writer = Files.newBufferedWriter(products.resolve("elements.tsv"))) {
            writer.write("GENE_ID\tSYMBOL\tMAPPED\tSCORED\tREPETITIVE_INDELS\tPARTIAL_MNP\tSEED\tSCORES\tDRAWS\tGE\tLE\tSTATUS\n");
            for (Row r : rows) {
                Gene g = r.job.gene;
                String outcome = r.mutations == 0 ? "no-scored-mutations" : "tested";
                writer.write(g.id() + "\t" + g.symbol() + "\t" + g.mutations().size() + "\t" + r.mutations + "\t"
                        + r.repeats + "\t" + r.partial + "\t" + r.job.seed + "\t" + r.alternatives + "\t"
                        + r.draws + "\t" + r.above + "\t" + r.below + "\t" + outcome + "\n");
            }
        }
        tested.sort(Comparator.comparingDouble(row -> row.p[0]));
        try (var writer = new BufferedWriter(new OutputStreamWriter(
                new GZIPOutputStream(Files.newOutputStream(products.resolve("oncodrivefml.tsv.gz"))), StandardCharsets.UTF_8))) {
            writer.write("GENE_ID\tMUTS\tMUTS_RECURRENCE\tSAMPLES\tP_VALUE\tQ_VALUE\tP_VALUE_NEG\tQ_VALUE_NEG\tSNP\tMNP\tINDELS\tSYMBOL\n");
            for (Row r : tested) {
                Gene g = r.job.gene;
                writer.write(g.id() + "\t" + r.mutations + "\t" + r.sites + "\t" + r.samples + "\t"
                        + r.p[0] + "\t" + numeric(r.q[0]) + "\t" + r.p[1] + "\t" + numeric(r.q[1]) + "\t"
                        + r.snps + "\t" + r.mnps + "\t" + r.indels + "\t" + g.symbol() + "\n");
            }
        }
    }
}
