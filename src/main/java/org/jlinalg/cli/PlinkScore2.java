/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.PlinkScore2Inputs.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** R048 PLINK 2 autosomal sum scores and optional case/control evaluation. */
final class PlinkScore2 {
    private PlinkScore2() {}
    static final Set<String> ALLOWED = Set.of("task", "options-file", "out", "bfile", "weights", "parts",
            "layout", "keep", "small-sample", "fam", "phenotype-source", "iid-mode", "evaluate", "seed");
    static final String HELP = """
            plink-tools --task score2 --bfile PREFIX (--weights FILE | --parts MANIFEST) --out NEW
              R048 PLINK 2 autosomal sums. Choose --layout prs-cs (2,4,6) or plain (1,2,3).
              --parts has one column named weights. First PRS-CS row per ID in file order wins.
              Duplicate BIM IDs are excluded. Check variants.tsv for unused weights.
              --keep FID_IID_FILE. Use 50 or more retained founders. For tests only, --small-sample true.
              --fam MATCHED_FAM or --phenotype-source FAM [--iid-mode exact|prefix]
              Optional --evaluate true [--seed 1] uses 1 for controls and 2 for cases.
              Keep scores.tsv and score-input.tsv private. Review WARNINGS.md before use.
              Exit 3: restore inputs or check overlap. Exit 2: fix the data or settings.
            """;

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        PlinkToolsCli.validateOptions(opts, ALLOWED);
        return execute("plink-tools", "score2", opts, out, err, (dir, manifest, warnings) -> {
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256", parsed.recipeSha256());
            String layout = opts.getOrDefault("layout", "prs-cs");
            if (!Set.of("prs-cs", "plain").contains(layout)) throw new IOException("Use --layout prs-cs or plain");
            boolean evaluate = PhmTables.flag(opts, "evaluate", false);
            boolean small = PhmTables.flag(opts, "small-sample", false);
            if (!evaluate && opts.containsKey("seed")) throw new IOException("--seed requires --evaluate true");
            int seed = PhmTables.positive(opts.getOrDefault("seed", "1"), "seed");
            Path prefix = Path.of(required(opts, "bfile")).toAbsolutePath().normalize();
            Pin fam = Pin.read(Path.of(prefix + ".fam")), bim = Pin.read(Path.of(prefix + ".bim"));
            Pin bed = Pin.read(Path.of(prefix + ".bed"));
            manifest.put("fam_sha256", fam.sha256());
            manifest.put("bim_sha256", bim.sha256());
            manifest.put("bed_sha256", bed.sha256());
            var files = sources(opts, manifest);
            manifest.put("ordered_weights_sha256", files.stream().map(Pin::sha256).toList());
            try (var data = PlinkBedDataset.open(prefix, Set.of());
                 var audit = output(dir, "variants.tsv", "part", "line", "ID", "named_allele", "weight",
                         "status", "first_part", "first_line", "bim_matches", "bim_row", "other_allele",
                         "reference_alleles", "mean_dosage")) {
                int[] index = PlinkProfileInputs.cohort(data.samples(), opts, manifest, warnings);
                String[] y = phenotypes(fam, opts, index, manifest);
                var panel = new Panel(index, data.samples());
                if (panel.founders < 50) {
                    if (!small) throw new IOException("Fewer than 50 retained founders. Use a larger panel"
                            + " or set --small-sample true for a test only");
                    warnings.add("Small sample override. Frequencies from fewer than 50 founders"
                            + " may be unreliable. Use a larger panel before interpretation.");
                }
                var selected = new LinkedHashMap<String,Predictor>();
                int repeated = 0;
                for (int i = 0; i < files.size(); i++)
                    repeated += addWeights(selected, files.get(i), i+1, layout.equals("plain"),
                            opts.containsKey("parts"), audit);
                if (repeated > 0) warnings.add("Discarded " + repeated + " later weight rows. Check the order"
                        + " and DUPLICATE_WEIGHT entries. The first row wins even if it cannot be scored.");
                locate(bim, selected, data.variantCount());
                panel.calculate(data, selected, audit, warnings);
                manifest.put("founders", panel.founders);
                manifest.put("samples", index.length);
                manifest.put("repeated_weights", repeated);
                manifest.put("variant_status", panel.counts);
                panel.write(dir, y, warnings, evaluate, seed);
            }
            for (var file : files) file.check();
            fam.check();
            bim.check();
            bed.check();
            warnings.add("Protect individual data. Check genome build, strand, effect allele and sample order."
                    + " Only ID and named allele determine a match. No absolute risk calibration is performed.");
        });
    }

    private static final class Panel {
        private static final MathContext DISPLAY = new MathContext(6, RoundingMode.HALF_EVEN);
        private final int[] index, called, named, copies;
        private final PlinkBedDataset.Sample[] people;
        private int founders;
        private final double[] sum;
        private final Map<String,Integer> counts = new TreeMap<>();

        Panel(int[] index, List<PlinkBedDataset.Sample> samples) {
            this.index = index;
            int n = index.length;
            called = new int[n];
            named = new int[n];
            copies = new int[n];
            people = new PlinkBedDataset.Sample[n];
            sum = new double[n];
            for (int i=0; i<n; i++) {
                people[i] = samples.get(index[i]);
                if (people[i].founder()) founders++;
            }
        }

        void calculate(PlinkBedDataset data, Map<String,Predictor> selected, TableWriter audit,
                       List<String> warnings) throws IOException {
            int fallback = 0;
            for (var entry : selected.entrySet()) {
                Predictor p = entry.getValue();
                String status = p.status();
                counts.merge(status, 1, Integer::sum);
                if (!status.equals("SCORED")) {
                    audit.printRecord(p.part, p.line, entry.getKey(), p.allele, p.beta, status, p.part, p.line,
                            p.matches, p.matches == 1 ? p.row+1 : "", "", "", "");
                    continue;
                }
                byte[] packed = data.readPackedRow(p.row);
                boolean first = p.allele.equals(p.a1);
                int reference = 0, observed = 0;
                for (int i=0; i<index.length; i++) {
                    int s = index[i], code = (packed[s >> 2] >>> (2 * (s & 3))) & 3;
                    if (code == 1) {
                        copies[i] = -1;
                        continue;
                    }
                    int a1 = code == 0 ? 2 : code == 2 ? 1 : 0;
                    if ((a1 > 0 && p.a1.equals("0")) || (a1 < 2 && p.a2.equals("0")))
                        throw new IOException("Unresolved observed BIM allele at " + entry.getKey());
                    copies[i] = first ? a1 : 2 - a1;
                    called[i] += 2;
                    named[i] += copies[i];
                    if (people[i].founder()) {
                        observed += copies[i];
                        reference++;
                    }
                }
                if (reference == 0) fallback++;
                double mean = reference == 0 ? 1 : observed / (double) reference;
                for (int i=0; i<index.length; i++) {
                    sum[i] += p.beta * (copies[i] < 0 ? mean : copies[i]);
                    if (!Double.isFinite(sum[i])) throw new IOException("Score overflow at " + entry.getKey());
                }
                audit.printRecord(p.part, p.line, entry.getKey(), p.allele, p.beta, status, p.part, p.line,
                        1, p.row+1, first ? p.a2 : p.a1, 2*reference, mean);
            }
            if (counts.size() > 1 || !counts.containsKey("SCORED"))
                warnings.add("Weight resolution " + counts + ". Check absent IDs, allele mismatches and"
                        + " duplicated BIM IDs. All copies of a duplicated genotype ID are skipped.");
            if (!counts.containsKey("SCORED")) throw new Unavailable("No usable weights. Check ID and allele overlap");
            if (fallback > 0) warnings.add(fallback + " markers have no retained founder calls. One copy"
                    + " was imputed. Check reference_alleles in variants.tsv.");
        }

        void write(Path dir, String[] y, List<String> warnings, boolean evaluate, int seed) throws IOException {
            double[] printed = new double[index.length];
            int empty = 0;
            try (var scores = output(dir, "scores.tsv", "FID", "IID", "PHENO1", "ALLELE_CT",
                    "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_SUM", "status");
                 var projection = output(dir, "score-input.tsv", "IID", "PHENO1", "SCORE1_SUM")) {
                for (int i=0; i<index.length; i++) {
                    var s = people[i];
                    if (called[i] == 0) empty++;
                    scores.printRecord(s.familyId(), s.individualId(), y[i], called[i], named[i], sum[i],
                            called[i] == 0 ? "NO_CALLS" : "SCORED");
                    // The authors' R analysis consumes the six-significant-digit .sscore column.
                    printed[i] = new BigDecimal(sum[i], DISPLAY).doubleValue();
                    if (!Double.isFinite(printed[i])) throw new IOException("Rounded score overflow");
                    projection.printRecord(s.individualId(), y[i], printed[i]);
                }
            }
            if (empty > 0) warnings.add(empty + " NO_CALLS profiles are fully imputed. Do not interpret"
                    + " individual values. Evaluation retains these rows when phenotyped, as in the source."
                    + " Check the cohort and repeat with an explicit --keep file where appropriate.");
            if (evaluate) PlinkScore2Evaluation.write(dir, y, printed, seed, warnings);
        }
    }
}
