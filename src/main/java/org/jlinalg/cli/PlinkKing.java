/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.KingKinshipThreshold;
import org.jlinalg.genetics.KingKinshipThreshold.Formula;
import org.jlinalg.genetics.KingKinshipThreshold.Rule;
import org.jlinalg.genetics.KingRobustKinship;
import org.jlinalg.genetics.KingRobustKinship.Pair;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native human autosomal KING-robust screen. Cohort membership and family IDs are independent. */
final class PlinkKing {
    static final Set<String> ALLOWED = Set.of("task", "options-file", "bfile", "out", "keep",
            "cutoff", "boundary", "formula", "groups", "cross-cutoff", "selection", "batch-pairs");
    static final String HELP = """
            plink-tools --task king --bfile PREFIX --cutoff DECIMAL --boundary gt|ge --out NEW
              [--groups TSV --cross-cutoff DECIMAL] [--formula between|pedigree]
              [--keep FILE] [--selection none|prune] [--batch-pairs 200000]
              Use prefiltered human autosomal BED/BIM/FAM. Optional keep has FID IID without header.
              Groups TSV header is FID IID GROUP. Supply one tab-separated row per retained sample.
              gt flags strictly above the cutoff, ge includes equality. Cutoffs range from 0 to 0.5.
              Between (default) uses the smaller heterozygote count. Pedigree uses the average
              for matching nonzero FIDs. Cohort groups change only the cutoff applied.
              Read WARNINGS.md and pairs.tsv. Prune optionally proposes keep.tsv and remove.tsv.
              Check all unresolved pairs before selection. Exit 3 skips unavailable inputs or
              no informative pairs. Exit 2 requires correcting the data or options.
            """;
    private static final Pattern AUTOSOME = Pattern.compile("[1-9]|1[0-9]|2[0-2]");
    private record Key(String fid, String iid) {}

    private final String cutoff, cross;
    private final Rule rule;
    private final boolean pedigree, prune;
    private final int batch;
    private long flagged, unresolved, equal, crossPairs, averagePairs;

    private PlinkKing(Map<String,String> options) throws IOException {
        cutoff = threshold(options, "cutoff");
        if (options.containsKey("groups") != options.containsKey("cross-cutoff"))
            throw new IOException("Specify --groups and --cross-cutoff together");
        cross = options.containsKey("groups") ? threshold(options, "cross-cutoff") : null;
        rule = switch (required(options, "boundary")) {
            case "gt" -> Rule.GREATER_THAN;
            case "ge" -> Rule.GREATER_THAN_OR_EQUAL;
            default -> throw new IOException("Use --boundary gt or ge");
        };
        pedigree = switch (options.getOrDefault("formula", "between")) {
            case "between" -> false;
            case "pedigree" -> true;
            default -> throw new IOException("Use --formula between or pedigree");
        };
        prune = switch (options.getOrDefault("selection", "none")) {
            case "none" -> false;
            case "prune" -> true;
            default -> throw new IOException("Use --selection none or prune");
        };
        batch = integer(options, "batch-pairs", 200000, 1, 1000000);
    }

    private static String threshold(Map<String,String> opts, String name) throws IOException {
        String value = required(opts, name);
        try {
            KingKinshipThreshold.evaluate(new KingRobustKinship.Counts(0,0,0,0,0), Formula.BETWEEN_MINIMUM, value);
        } catch (IllegalArgumentException ex) {
            throw new IOException("Check --" + name + ". Use a decimal from 0 through 0.5", ex);
        }
        return value;
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return execute("plink-tools", "king", opts, out, err, (dir, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(opts, ALLOWED);
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256", parsed.recipeSha256());
            var screen = new PlinkKing(opts);
            Path prefix = Path.of(required(opts, "bfile")).toAbsolutePath().normalize();
            var pins = new ArrayList<Pin>();
            for (String ext : List.of("bed", "bim", "fam")) {
                var pin = Pin.read(Path.of(prefix + "." + ext));
                manifest.put(ext + "_sha256", pin.sha256());
                pins.add(pin);
            }
            try (var bed = PlinkBedDataset.open(prefix, Set.of())) {
                int[] index = PlinkProfileInputs.cohort(bed.samples(), opts, manifest, warnings);
                if (index.length < 2) throw new Unavailable("Need at least two samples. Check --keep and the FAM");
                var samples = Arrays.stream(index).mapToObj(bed.samples()::get).toList();
                String[] groups = groups(opts, samples, manifest);
                markers(pins.get(1).path(), bed.variantCount(), warnings);
                screen.scan(dir, bed, index, samples, groups, manifest, warnings);
            }
            for (var pin : pins) pin.check();
            warnings.add("Protect individual reports. Check coverage, ancestry, marker selection and "
                    + "the stated threshold before interpreting a flag. No input sample was removed.");
        });
    }

    private static String[] groups(Map<String,String> opts, List<Sample> samples,
                                   Map<String,Object> manifest) throws IOException {
        if (!opts.containsKey("groups")) return null;
        var source = PhmTables.input(opts, "groups");
        var labels = new HashMap<Key,String>();
        try (var in = textReader(source.path())) {
            if (!"FID\tIID\tGROUP".equals(in.readLine()))
                throw new IOException("Expected tab-separated FID IID GROUP header in --groups");
            for (String line; (line = in.readLine()) != null;) {
                String[] v = line.split("\t", -1);
                if (v.length != 3 || v[2].isBlank() || !v[2].equals(v[2].strip())
                        || labels.put(new Key(v[0], v[1]), v[2]) != null)
                    throw new IOException("Expected unique FID IID pairs and nonblank group labels");
            }
        }
        source.check();
        manifest.put("groups_sha256", source.sha256());
        String[] group = new String[samples.size()];
        for (int i = 0; i < group.length; i++) {
            Sample s = samples.get(i);
            group[i] = labels.remove(new Key(s.familyId(), s.individualId()));
            if (group[i] == null) throw new IOException("Missing retained FID IID in --groups");
        }
        if (!labels.isEmpty()) throw new IOException("Unexpected FID IID in --groups. Supply only retained samples");
        return group;
    }

    private static void markers(Path bim, long expected, List<String> warnings) throws IOException {
        long n = 0, unknown = 0;
        try (var input = textReader(bim)) {
            for (String line; (line = input.readLine()) != null;) {
                if (line.isBlank()) continue;
                n++;
                String[] v = PlinkProfileInputs.SPACE.split(line.strip());
                if (v.length != 6 || !AUTOSOME.matcher(v[0]).matches() || Long.parseLong(v[3]) < 0)
                    throw new IOException("Use human autosomes 1..22 and nonnegative positions at BIM row " + n);
                if (missing(v[4]) || missing(v[5])) unknown++;
                else if (v[4].equalsIgnoreCase(v[5])) throw new IOException("Identical allele labels at BIM row " + n);
            }
        }
        if (n != expected) throw new IOException("BIM row count changed");
        if (unknown > 0) warnings.add(unknown + " BIM rows have missing allele labels. Check the input. "
                + "Counts use only the hard calls.");
    }

    private static boolean missing(String allele) {
        return allele.equals("0") || allele.equals(".");
    }

    private void scan(Path dir, PlinkBedDataset bed, int[] index, List<Sample> samples,
                      String[] groups, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = index.length;
        long total = (long) n * (n - 1) / 2;
        manifest.put("samples", n);
        manifest.put("variants", bed.variantCount());
        manifest.put("pairs", total);
        manifest.put("batch_pairs", batch);
        manifest.put("bed_passes", (total + batch - 1) / batch);
        if (bed.variantCount() > Integer.MAX_VALUE) throw new IOException("Select at most 2147483647 variants");
        if (prune && (long) n * n > 8L * 256 * 1024 * 1024)
            throw new IOException("Pruning graph exceeds 256 MiB. Reduce the sample set or omit --selection prune");
        if (groups != null && Arrays.stream(groups).distinct().count() == 1)
            warnings.add("Only one cohort remains. Check --groups and --keep. No cross-cohort cutoff was applied.");
        var graph = prune ? new PlinkKingPrune(n) : null;
        try (var out = output(dir, "pairs.tsv", "FID1", "IID1", "FID2", "IID2", "SCOPE", "FORMULA",
                "NSNP", "HETHET", "IBS0", "HET1_HOM2", "HOM1_HET2", "NUMERATOR", "DENOMINATOR",
                "KINSHIP", "CUTOFF", "COMPARISON", "DECISION")) {
            var pairs = new ArrayList<Pair>((int) Math.min(total, batch));
            for (int hi = 1; hi < n; hi++) {
                for (int lo = 0; lo < hi; lo++) {
                    pairs.add(new Pair(hi, lo));
                    if (pairs.size() == batch || hi == n - 1 && lo == hi - 1) {
                        count(bed, index, samples, groups, graph, pairs, out);
                        pairs.clear();
                    }
                }
            }
        }
        manifest.put("flagged_pairs", flagged);
        manifest.put("unresolved_pairs", unresolved);
        manifest.put("equal_pairs", equal);
        manifest.put("cross_cohort_pairs", crossPairs);
        manifest.put("average_denominator_pairs", averagePairs);
        if (unresolved == total)
            throw new Unavailable("All KING pairs are unresolved. Check marker overlap and heterozygosity");
        if (unresolved > 0) {
            warnings.add(unresolved + " unresolved pairs. Inspect NSNP and heterozygote counts. "
                    + "Do not classify them as unrelated. Correct the panel before selection.");
            if (prune) {
                manifest.put("selection_status", "skipped");
                warnings.add("SKIPPED pruning because some pairs are unresolved. No keep or remove list was written.");
            }
        } else if (prune) {
            graph.write(dir, samples, manifest);
            manifest.put("selection_status", "completed");
            warnings.add("Review pruning.tsv before using keep.tsv or remove.tsv. "
                    + "Greedy selection depends on FAM order and does not guarantee a largest subset.");
        }
    }

    private void count(PlinkBedDataset bed, int[] index, List<Sample> samples, String[] groups,
                       PlinkKingPrune graph, List<Pair> pairs, TableWriter out) throws IOException {
        // A keep list never changes sample offsets in packed BED rows.
        List<Pair> targets = index.length == bed.samples().size() ? pairs :
                pairs.stream().map(p -> new Pair(index[p.first()], index[p.second()])).toList();
        var counter = new KingRobustKinship.Accumulator(bed.samples().size(), targets,
                (int) bed.variantCount(), 256L << 20);
        for (long k = 0; k < bed.variantCount(); k++) counter.acceptPackedBed(bed.readPackedRow(k));
        counter.finish();
        for (int k = 0; k < pairs.size(); k++) {
            Pair pair = pairs.get(k);
            int i = pair.first(), j = pair.second();
            boolean other = groups != null && !groups[i].equals(groups[j]);
            String scope = groups == null ? "pooled" : other ? "cross" : "within";
            if (other) crossPairs++;
            boolean flag = report(out, samples.get(i), samples.get(j), scope,
                    other ? cross : cutoff, counter.estimate(k).counts());
            if (flag && graph != null) graph.flag(i, j);
        }
    }

    private boolean report(TableWriter out, Sample a, Sample b, String scope, String limit,
                           KingRobustKinship.Counts counts) throws IOException {
        boolean average = pedigree && !a.familyId().equals("0") && a.familyId().equals(b.familyId());
        if (average) averagePairs++;
        var ratio = KingKinshipThreshold.evaluate(counts,
                average ? Formula.WITHIN_AVERAGE : Formula.BETWEEN_MINIMUM, limit);
        boolean usable = ratio.denominator() != 0;
        boolean flag = usable && ratio.passes(rule);
        if (!usable) unresolved++;
        if (flag) flagged++;
        if (ratio.comparison() == KingKinshipThreshold.Comparison.EQUAL) equal++;
        out.printRecord(a.familyId(), a.individualId(), b.familyId(), b.individualId(), scope,
                average ? "average" : "minimum", counts.jointlyCalled(), counts.bothHeterozygous(),
                counts.oppositeHomozygotes(), counts.firstHetSecondHom(), counts.firstHomSecondHet(),
                ratio.numerator(), ratio.denominator(),
                usable ? Double.toString((double) ratio.numerator() / ratio.denominator()) : "NA",
                limit, ratio.comparison(), !usable ? "UNRESOLVED" : flag ? "FLAG" : "PASS");
        return flag;
    }
}
