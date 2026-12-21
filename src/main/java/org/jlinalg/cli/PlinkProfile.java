/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.PlinkProfileInputs.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native autosomal PLINK 1.9 linear scores from BED hard calls. */
final class PlinkProfile {
    private PlinkProfile() {}
    static final Set<String> ALLOWED = Set.of("task", "options-file", "bfile", "weights", "columns",
            "header", "models", "keep", "mode", "missing", "center", "nonfounders", "keep-allele-order", "out");
    static final String HELP = """
            plink-tools --task score --bfile PREFIX (--weights FILE | --models TABLE) --out NEW
              Single model: --columns 1,2,3 (ID, named allele, weight) --header false
              Batch TSV: model, weights, columns, header. Weight paths relative to the TSV.
              --mode average|sum --missing mean|omit --center false --nonfounders false
              --keep FID_IID_FILE --keep-allele-order false. Use true or false for flags.
              Diploid autosomal BED only. Match ID and named allele exactly. No strand inference.
              Protect individual scores. Inspect WARNINGS.md, scores.tsv and variants.tsv.
              Exit 3: restore missing inputs or check overlap. Exit 2: fix inputs and options.
            """;

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        PlinkToolsCli.validateOptions(opts, ALLOWED);
        return execute("plink-tools", "score", opts, out, err, (dir, manifest, warnings) -> {
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256", parsed.recipeSha256());
            String mode = opts.getOrDefault("mode", "average");
            String missing = opts.getOrDefault("missing", "mean");
            if (!Set.of("average","sum").contains(mode) || !Set.of("mean","omit").contains(missing))
                throw new IOException("Choose --mode average or sum and --missing mean or omit");
            var settings = new Settings(mode.equals("sum"), missing.equals("omit"),
                    PhmTables.flag(opts, "center", false), PhmTables.flag(opts, "nonfounders", false),
                    PhmTables.flag(opts, "keep-allele-order", false));
            if (settings.omit && (settings.sum || settings.center))
                throw new IOException("--missing omit requires an uncentered average");
            var models = models(opts, manifest);
            var prefix = Path.of(required(opts, "bfile")).toAbsolutePath().normalize();
            var pins = new ArrayList<Pin>();
            for (String ext : List.of("bed","bim","fam")) {
                var pin = Pin.read(Path.of(prefix + "." + ext));
                manifest.put(ext + "_sha256", pin.sha256());
                pins.add(pin);
            }
            var details = new ArrayList<Map<String,Object>>();
            manifest.put("profiles", details);
            try (var bed = PlinkBedDataset.open(prefix, Set.of());
                 var scores = output(dir, "scores.tsv", "model", "FID", "IID", "CNT", "CNT2", "DENOM",
                         settings.sum ? "SCORESUM" : "SCORE", "status");
                 var report = output(dir, "variants.tsv", "model", "weight_line", "ID", "named_allele",
                         "weight", "status", "BIM_A1", "BIM_A2", "frequency_alleles", "named_frequency", "effective_A1")) {
                int[] selected = cohort(bed.samples(), opts, manifest, warnings);
                boolean[] reference = new boolean[selected.length];
                for (int i = 0; i < selected.length; i++)
                    reference[i] = settings.nonfounders || bed.samples().get(selected[i]).founder();
                for (var model : models)
                    details.add(settings.score(model, bed, pins.get(1), selected, reference, scores, report, warnings));
            }
            for (Pin pin : pins) pin.check();
            for (Model model : models) model.file().check();
            warnings.add("Protect scores.tsv as individual data. Check the build, strand, allele orientation and "
                    + "variant coverage before interpretation. Scores are uncalibrated.");
        });
    }

    private static double finite(double x) throws IOException {
        if (!Double.isFinite(x)) throw new IOException("Score overflow. Check the coefficient scale");
        return x;
    }

    private static int copies(byte[] row, int sample, boolean first) {
        int bits = (row[sample >> 2] >> (2 * (sample & 3))) & 3;
        if (bits == 1) return -1;
        int a1 = bits == 0 ? 2 : bits == 2 ? 1 : 0;
        return first ? a1 : 2 - a1;
    }

    private record Settings(boolean sum, boolean omit, boolean center, boolean nonfounders, boolean keepOrder) {
        Map<String,Object> score(Model model, PlinkBedDataset bed, Pin bim, int[] selected,
                                 boolean[] reference, TableWriter scores, TableWriter variants,
                                 List<String> warnings) throws IOException {
            var weights = weights(model);
            int n = selected.length;
            int[] called = new int[n], named = new int[n], dosage = new int[n];
            double[] total = new double[n];
            int used = 0, fallback = 0;
            long ordinal = 0;
            double scale = 0, baseline = 0;
            try (var in = textReader(bim.path())) {
                for (String line; (line = in.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    String[] v = SPACE.split(line.strip());
                    if (v.length != 6) throw new IOException("Expected six BIM fields at row " + (ordinal + 1));
                    long row = ordinal++;
                    String id = v[1], a1 = v[4], a2 = v[5];
                    var w = weights.get(id);
                    if (w == null) continue;
                    if (w.seen) throw new IOException("Duplicate weighted ID in BIM " + id);
                    w.seen = true;
                    if (!v[0].matches("[1-9]|1[0-9]|2[0-2]") || Long.parseLong(v[3]) < 0)
                        throw new IOException("Use autosomes 1 to 22 and nonnegative positions for " + id);
                    if (a1.equalsIgnoreCase(a2) || Set.of(".", "0").contains(a1) || Set.of(".", "0").contains(a2))
                        throw new IOException("Supply two distinct, resolved BIM alleles for " + id);
                    boolean first = w.allele.equals(a1);
                    if (!first && !w.allele.equals(a2)) {
                        variants.printRecord(model.name(), w.line, id, w.allele, w.value, "ALLELE_MISMATCH",
                                a1, a2, "", "", "");
                        continue;
                    }
                    byte[] packed = bed.readPackedRow(row);
                    int alleles = 0, count = 0;
                    for (int i = 0; i < n; i++) {
                        dosage[i] = copies(packed, selected[i], first);
                        if (dosage[i] >= 0 && reference[i]) {
                            count += dosage[i];
                            alleles += 2;
                        }
                    }
                    if (alleles == 0) fallback++;
                    double p = alleles == 0 ? 0.5 : count / (double) alleles;
                    // PLINK puts the minor allele first unless instructed to retain BIM order.
                    boolean flip = !keepOrder && (first ? p > 0.5 : p < 0.5);
                    String effectiveA1 = flip ? a2 : a1;
                    variants.printRecord(model.name(), w.line, id, w.allele, w.value, "SCORED",
                            a1, a2, alleles, p, effectiveA1);
                    used++;
                    scale = finite(scale + 2 * Math.abs(w.value));
                    // Accumulate the common offset and per-sample corrections separately,
                    // in BIM order, as in PLINK 1.9 score_report().
                    boolean effectIsA1 = first != flip;
                    double effect = 2 * w.value;
                    if (!effectIsA1) {
                        if (!center) baseline = finite(baseline + effect);
                        effect = -effect;
                    }
                    double a2Frequency = alleles == 0 ? 0.5
                            : (effectIsA1 ? alleles - count : count) / (double) alleles;
                    double correction = (1 - a2Frequency) * effect;
                    if (center) baseline = finite(baseline - correction);
                    else if (omit) correction = effectIsA1 ? 0 : effect;
                    for (int i = 0; i < n; i++) {
                        if (dosage[i] < 0) {
                            total[i] = finite(total[i] + correction);
                        } else {
                            called[i] += 2;
                            named[i] += dosage[i];
                            int a1Copies = effectIsA1 ? dosage[i] : 2 - dosage[i];
                            total[i] = finite(total[i] + a1Copies * (effect * 0.5));
                        }
                    }
                }
            }
            if (ordinal != bed.variantCount()) throw new IOException("BIM row count changed");
            bim.check();
            for (var entry : weights.entrySet()) {
                var w = entry.getValue();
                if (!w.seen) variants.printRecord(model.name(), w.line, entry.getKey(), w.allele,
                        w.value, "ABSENT", "", "", "", "", "");
            }
            if (used == 0) throw new Unavailable("No usable weights for " + model.name()
                    + ". Check ID, allele and build compatibility");
            if (used != weights.size()) warnings.add(model.name() + " used " + used + " of " + weights.size()
                    + " weights. Check excluded IDs and allele mismatches in variants.tsv.");
            if (fallback > 0) warnings.add(model.name() + " has " + fallback
                    + " variants without reference calls. Frequency defaults to 0.5. Review frequency_alleles.");
            int empty = 0;
            for (int i = 0; i < n; i++) {
                var sample = bed.samples().get(selected[i]);
                int denom = omit ? called[i] : 2 * used;
                double value = finite(baseline + total[i]);
                if (Math.abs(value) < scale * 0x1p-53) value = 0;
                else if (!sum) value = denom == 0 ? Double.NaN : value / denom;
                if (called[i] == 0) empty++;
                scores.printRecord(model.name(), sample.familyId(), sample.individualId(), called[i], named[i],
                        denom, Double.isNaN(value) ? "nan" : Double.toString(value), called[i] == 0 ? "NO_CALLS" : "SCORED");
            }
            if (empty > 0) warnings.add(model.name() + " has " + empty
                    + " samples with no calls. Exclude NO_CALLS rows from interpretation, including imputed values, zero or nan.");
            return Map.of("model", model.name(), "weights_sha256", model.file().sha256(),
                    "weights", weights.size(), "used", used, "no_frequency", fallback, "no_calls", empty,
                    "samples", n, "columns", List.of(model.id()+1, model.allele()+1, model.beta()+1),
                    "header", model.header());
        }
    }
}
