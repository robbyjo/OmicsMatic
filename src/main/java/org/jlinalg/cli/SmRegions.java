/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import jdistlib.ChiSquare;
import org.jlinalg.stats.NumpyRandomState;
import static org.jlinalg.cli.SmRegionsInputs.*;

/** Mutation enrichment in genomic regions, following the SMRegions 0.1 single-partition calculation. */
final class SmRegions {
    private SmRegions() {}

    static final String HELP = """
        intogen smregions --mutations TSV --elements TSV --regions TSV --reference FASTA
            --seed N [--signature JSON] [--sampling 1000] [--muts-min 3] --out NEW
        Use matching one-based hg38 coordinates for the IntOGen v2023 profile and plain FASTA.
        All tables may be gzip compressed. Signature weights use the genomic triplet and ALT.
        See docs/literature/intogen/SMREGIONS.md for headers, boundary rules and source limitations.
        Inspect WARNINGS.md before passing smregions.tsv.gz to intogen fit.
        """;

    static Map<String,Object> run(Map<String,String> o, Path products) throws IOException {
        long seed = Long.parseLong(FollowupSupport.required(o, "seed"));
        int samples = Integer.parseInt(o.getOrDefault("sampling", "1000"));
        int minimum = Integer.parseInt(o.getOrDefault("muts-min", "3"));
        if (samples < 1 || minimum < 1) throw new IOException("Use positive --sampling and --muts-min values");
        var master = new NumpyRandomState(seed);
        Path mutations = IntogenCli.file(o, "mutations"), segments = IntogenCli.file(o, "elements");
        Path intervals = IntogenCli.file(o, "regions"), fasta = IntogenCli.file(o, "reference");
        double[] weights = o.containsKey("signature") ? signature(IntogenCli.file(o, "signature")) : null;
        var warnings = new ArrayList<String>();
        var output = new ArrayList<Score>();
        int mapped, eligible = 0, empty = 0, noMass = 0, noHits = 0, depleted = 0;
        try (var reference = new SmRegionsReference(fasta);
             var audit = Files.newBufferedWriter(products.resolve("elements.tsv"))) {
            audit.write("ELEMENT\tTOTAL_MUTS_GENE\tSEED\tREGIONS\tSIMULATABLE_BASES\tSTATUS\n");
            var elements = SmRegionsInputs.read(mutations, segments, intervals, reference, warnings);
            mapped = elements.size();
            // Seeds are assigned to eligible IDs before the upstream work queue is sorted by size.
            var queue = new ArrayList<Job>();
            for (var e : elements) {
                if (e.positions().size() < minimum) {
                    audit(audit, e, null, 0, "below-minimum");
                    continue;
                }
                int next;
                do { next = master.nextInt(); } while (next == -1);
                queue.add(new Job(e, Integer.toUnsignedLong(next)));
            }
            eligible = queue.size();
            queue.sort(Comparator.comparingInt((Job job) -> job.element.positions().size()).reversed());
            for (Job job : queue) {
                Element e = job.element;
                if (e.regions().isEmpty()) {
                    audit(audit, e, job.seed, 0, "no-regions");
                    empty++;
                    continue;
                }
                int total = e.positions().size();
                long draws = (long) total * samples;
                // The original continuation loop never consumes its outstanding partitions.
                if (draws >= 200_000_000L)
                    throw new IOException("Multiple SMRegions partitions for " + e.id()
                            + " are unsupported. Reduce --sampling and report the changed simulation count.");
                var bg = new Background(reference, e.segments(), weights);
                if (bg.size == 0) {
                    audit(audit, e, job.seed, 0, "zero-background");
                    noMass++;
                    continue;
                }
                audit(audit, e, job.seed, bg.size, "sampled");
                Counts simulated = bg.sample(job.seed, (int) draws);
                int[] observed = e.positions().stream().mapToInt(Integer::intValue).sorted().toArray();
                for (Region region : e.regions()) {
                    int count = upper(observed, region.end()) - upper(observed, region.start() - 1);
                    if (count == 0) { noHits++; continue; }
                    double mean = simulated.in(region) / (double) samples;
                    if (count < mean) { depleted++; continue; }
                    output.add(new Score(region, total, count, mean));
                }
            }
        }
        int undefined = adjust(output);
        if (noMass != 0) warnings.add(noMass + " elements have zero background probability. See elements.tsv.");
        if (empty != 0) warnings.add(empty + " eligible elements have no mapped regions.");
        if (undefined != 0) warnings.add(undefined + " retained rows have undefined statistics and blank P and Q values.");
        if (output.isEmpty()) warnings.add("No region met the positive selection criteria. Check mapping and input counts.");
        warnings.add("SMRegions 0.1 counts observed segment endpoints but omits the last base of each segment "
                + "from its sampling background. BH correction includes only retained finite tests. "
                + "P042 did not identify its exact SMRegions installation or seed. These are supplied-input results.");
        write(products.resolve("smregions.tsv.gz"), output);
        var info = new LinkedHashMap<String,Object>();
        info.put("source", "bbglab/smregions@c7f4a22cbab9b7584f43088a6b8c25c06995f783");
        info.put("seed", seed);
        info.put("sampling", samples);
        info.put("muts_min", minimum);
        info.put("background", weights == null ? "uniform substitutions" : "triplet substitution weights");
        info.put("mapped_elements", mapped);
        info.put("eligible_elements", eligible);
        info.put("no_regions", empty);
        info.put("zero_background", noMass);
        info.put("unobserved_regions", noHits);
        info.put("depleted_regions", depleted);
        info.put("retained_regions", output.size());
        info.put("bh_tests", output.size() - undefined);
        info.put("warnings", warnings);
        return info;
    }

    private record Job(Element element, long seed) {}

    private static void audit(Writer out, Element e, Long seed, int bases, String status) throws IOException {
        out.write(e.id() + "\t" + e.positions().size() + "\t" + (seed == null ? "" : seed) + "\t"
                + e.regions().size() + "\t" + bases + "\t" + status + "\n");
    }

    private static final String BASES = "ACGT";

    private static int context(String seq, int i) {
        int a = BASES.indexOf(seq.charAt(i)), b = BASES.indexOf(seq.charAt(i + 1));
        int c = BASES.indexOf(seq.charAt(i + 2));
        return (a | b | c) < 0 ? -1 : (a * 16 + b * 4 + c) * 4;
    }

    static double weight(double[] weights, String change) {
        int ctx = context(change, 0);
        return ctx < 0 ? 0 : weights[ctx + BASES.indexOf(change.charAt(4))];
    }

    static double[] signature(Path file) throws IOException {
        var weights = new double[256];
        Set<String> seen = new HashSet<>();
        try (var json = new JsonReader(FollowupSupport.textReader(file))) {
            json.setStrictness(Strictness.STRICT);
            json.beginObject();
            while (json.hasNext()) {
                String key = json.nextName();
                if (!key.matches("[ACGT]{3}>[ACGT]") || key.charAt(1) == key.charAt(4) || !seen.add(key)
                        || json.peek() != JsonToken.NUMBER)
                    throw new IOException("Expected unique genomic substitution weights such as ACG>T. Check " + key);
                double value = json.nextDouble();
                if (!Double.isFinite(value) || value < 0) throw new IOException("Invalid weight for " + key);
                weights[context(key, 0) + BASES.indexOf(key.charAt(4))] = value;
            }
            json.endObject();
            if (json.peek() != JsonToken.END_DOCUMENT) throw new IOException("Trailing signature content");
        }
        return weights;
    }

    private static final class Background {
        final int[] positions;
        final double[] cdf;
        int size;

        Background(SmRegionsReference ref, List<Segment> segments, double[] weights) throws IOException {
            long length = segments.stream().mapToLong(s -> s.end() - (long) s.start()).sum();
            if (length > Integer.MAX_VALUE - 8) throw new IOException("Too many background positions in one element");
            positions = new int[(int) length];
            cdf = new double[(int) length];
            // Match Python sum(weights), then NumPy cumsum(weights / sum), in segment and A,C,G,T order.
            // Only the last cumulative value for each position is needed for region membership.
            double total = 0, cumulative = 0;
            for (int pass = 0; pass < 2; pass++) {
                for (Segment s : segments) {
                    if (s.start() < 2) throw new IOException("A segment needs a left flanking base");
                    if (s.start() == s.end()) continue;
                    String seq = ref.bases(s.chromosome(), s.start() - 1, s.end());
                    for (int i = 0; i + 2 < seq.length(); i++) {
                        int ctx = context(seq, i);
                        if (ctx < 0) continue;
                        double before = cumulative;
                        for (int alt = 0; alt < 4; alt++) {
                            if (BASES.charAt(alt) == seq.charAt(i + 1)) continue;
                            double w = weights == null ? 1 : weights[ctx + alt];
                            if (pass == 0) total += w;
                            else cumulative += w / total;
                        }
                        if (cumulative > before) {
                            positions[size] = s.start() + i;
                            cdf[size++] = cumulative;
                        }
                    }
                }
                if (!Double.isFinite(total)) throw new IOException("Signature weight sum overflowed");
                if (total == 0) return;
            }
            for (int i = 0; i < size; i++) cdf[i] /= cumulative;
        }

        Counts sample(long seed, int draws) {
            var random = new NumpyRandomState(seed);
            int[] hits = new int[size];
            for (int n = 0; n < draws; n++) {
                double u = random.uniform();
                int lo = 0, hi = size;
                while (lo < hi) {
                    int mid = (lo + hi) >>> 1;
                    if (u < cdf[mid]) hi = mid; else lo = mid + 1;
                }
                hits[lo]++;
            }
            // Sort after sampling to retain source ordering, overlapping segments and repeated sites.
            long[] ordered = new long[size];
            for (int i = 0; i < size; i++) ordered[i] = ((long) positions[i] << 32) | hits[i];
            Arrays.sort(ordered);
            int[] bases = new int[size], prefix = new int[size + 1];
            for (int i = 0; i < size; i++) {
                bases[i] = (int) (ordered[i] >>> 32);
                prefix[i + 1] = prefix[i] + (int) ordered[i];
            }
            return new Counts(bases, prefix);
        }
    }

    private static int upper(int[] sorted, int position) {
        int lo = 0, hi = sorted.length;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (sorted[mid] <= position) lo = mid + 1; else hi = mid;
        }
        return lo;
    }

    private record Counts(int[] bases, int[] prefix) {
        int in(Region r) { return prefix[upper(bases, r.end())] - prefix[upper(bases, r.start() - 1)]; }
    }

    private static final class Score {
        final Region region;
        final int total, count;
        final double mean, u, p;
        double q = Double.NaN;

        Score(Region region, int total, int count, double mean) {
            this.region = region;
            this.total = total;
            this.count = count;
            this.mean = mean;
            // SciPy xlogy(0, 0/0) is undefined. A positive observation with zero expectation has infinite U.
            double other = total - count;
            u = mean == total ? Double.NaN : 2 * count * Math.log(count / mean)
                    + (other == 0 ? 0 : 2 * other * Math.log(other / (total - mean)));
            p = Double.isNaN(u) ? Double.NaN : Double.isInfinite(u) ? 0 : ChiSquare.cumulative(u, 1, false, false);
        }
    }

    private static int adjust(List<Score> scores) throws IOException {
        List<Score> finite = scores.stream().filter(s -> Double.isFinite(s.p))
                .sorted(Comparator.comparingDouble(s -> s.p)).toList();
        if (finite.isEmpty() && !scores.isEmpty())
            throw new IOException("No finite SMRegions P values remain for BH correction. Check region coverage.");
        double previous = 1;
        for (int i = finite.size() - 1; i >= 0; i--) {
            var row = finite.get(i);
            previous = Math.min(previous, row.p / ((i + 1.0) / finite.size()));
            row.q = previous;
        }
        return scores.size() - finite.size();
    }

    private static String numeric(double value) {
        if (Double.isNaN(value)) return "";
        return value == Double.POSITIVE_INFINITY ? "inf" : Double.toString(value);
    }

    private static void write(Path path, List<Score> scores) throws IOException {
        try (var out = new BufferedWriter(new OutputStreamWriter(
                new GZIPOutputStream(Files.newOutputStream(path)), StandardCharsets.UTF_8))) {
            out.write("REGION\tHUGO_SYMBOL\tTOTAL_MUTS_GENE\tOBSERVED_REGION\tMEAN_SIMULATED\tU\tP_VALUE\tQ_VALUE\n");
            for (Score s : scores) {
                out.write(String.join("\t", s.region.id(), s.region.symbol(), Integer.toString(s.total),
                        Integer.toString(s.count), numeric(s.mean), numeric(s.u), numeric(s.p), numeric(s.q)));
                out.write('\n');
            }
        }
    }
}
