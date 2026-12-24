/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.cli.PlinkGenomeIbd.Mode;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native PI_HAT screen on prepared human autosomal calls in FAM order. */
final class PlinkGenome {
    private PlinkGenome() {}
    static final Set<String> ALLOWED = Set.of("task", "options-file", "bfile", "out", "keep",
            "cutoff", "boundary", "mode", "min", "max", "nonfounders", "ppc-gap", "report",
            "part", "parts");
    static final String HELP = """
            plink-tools --task genome --bfile PREFIX --out NEW [--keep FID_IID_FILE]
              [--mode bounded|unbounded|nudge] [--nonfounders yes|no] [--ppc-gap 500000]
              [--min PI_HAT] [--max PI_HAT] [--cutoff DECIMAL --boundary gt|ge]
              [--report all|flagged] [--part I --parts K]
              Supply sorted, QC-checked and LD-pruned human autosomal BED/BIM/FAM.
              Use FAM founders for frequencies by default. Compare all retained pairs.
              PI_HAT = Z2 + Z1/2. This is not KING kinship. Bounds are inclusive.
              gt flags values strictly above the cutoff and ge includes equality.
              The cutoff uses the unrounded estimate. The PPC gap is in base pairs.
              For parallel jobs, run parts 1 through K with identical inputs in separate
              directories. Check pairs.tsv and WARNINGS.md. No participants are removed.
              SKIP3 requires restoring missing files or informative data. For FAIL2,
              fix the reported input or option and rerun with a fresh output path.
            """;

    record Options(Mode mode, boolean nonfounders, int gap, double min, double max,
                   Double cutoff, boolean inclusive, boolean flaggedOnly, int part, int parts) {
        static Options parse(Map<String,String> opts) throws IOException {
            Mode mode = switch (opts.getOrDefault("mode", "bounded")) {
                case "bounded" -> Mode.BOUNDED;
                case "unbounded" -> Mode.UNBOUNDED;
                case "nudge" -> Mode.NUDGE;
                default -> throw new IOException("Choose --mode bounded, unbounded or nudge");
            };
            boolean nonfounders = switch (opts.getOrDefault("nonfounders", "no")) {
                case "yes" -> true;
                case "no" -> false;
                default -> throw new IOException("Choose --nonfounders yes or no");
            };
            boolean flags = switch (opts.getOrDefault("report", "all")) {
                case "all" -> false;
                case "flagged" -> true;
                default -> throw new IOException("Choose --report all or flagged");
            };
            if (opts.containsKey("boundary") != opts.containsKey("cutoff") || flags && !opts.containsKey("cutoff"))
                throw new IOException("Supply --cutoff and --boundary together. Both are required for --report flagged");
            Double cutoff = opts.containsKey("cutoff") ? number(opts, "cutoff", 0) : null;
            if (cutoff != null && (cutoff < 0 || cutoff > 1))
                throw new IOException("Require --cutoff between 0 and 1");
            boolean inclusive = switch (opts.getOrDefault("boundary", "gt")) {
                case "gt" -> false;
                case "ge" -> true;
                default -> throw new IOException("Choose --boundary gt or ge");
            };
            boolean bounds = opts.containsKey("min") || opts.containsKey("max");
            double min = bounds ? number(opts, "min", -1) : Double.NEGATIVE_INFINITY;
            double max = bounds ? number(opts, "max", 1) : Double.POSITIVE_INFINITY;
            if (bounds && (min < -1 || max > 1 || min > max))
                throw new IOException("Require -1 <= --min <= --max <= 1");
            if (opts.containsKey("parts") != opts.containsKey("part"))
                throw new IOException("Supply --part I and --parts K together");
            int parts = integer(opts, "parts", 1, 1, 1_000_000);
            return new Options(mode, nonfounders, integer(opts, "ppc-gap", 500000, 0, Integer.MAX_VALUE),
                    min, max, cutoff, inclusive, flags, integer(opts, "part", 1, 1, parts), parts);
        }
        boolean flag(double pi) { return cutoff != null && (inclusive ? pi >= cutoff : pi > cutoff); }
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return execute("plink-tools", "genome", opts, out, err, (dir, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(opts, ALLOWED);
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256", parsed.recipeSha256());
            var settings = Options.parse(opts);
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
                long pairs = (long)index.length * (index.length - 1) / 2;
                if (settings.parts() > pairs) throw new IOException("Use no more parts than pairs");
                var samples = Arrays.stream(index).mapToObj(bed.samples()::get).toList();
                var panel = new PlinkGenomePanel(bed, pins.get(1).path(), index, settings, manifest, warnings);
                panel.summary(dir, warnings);
                new PlinkGenomeReport(panel, settings, samples).write(dir, manifest, warnings);
            }
            for (var pin : pins) pin.check();
            warnings.add("Protect sample identifiers. Verify ancestry, LD pruning, frequency cohort and marker "
                    + "overlap before interpreting PI_HAT. No sample was removed. Do not apply KING cutoffs.");
        });
    }
}
